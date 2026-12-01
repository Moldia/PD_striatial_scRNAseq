"""Shared paths, metadata harmonisation and helpers for the revision reanalysis.

Analysis unit = donor x region ("unit" = f"{Subject}_{Region}"), per revision decision 2026-10-13.
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd

PROJECT = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum")
REV = Path(__file__).resolve().parents[2]   # repository root: results/, figures/ (analysis layout)
RESULTS = REV / "results"
FIGURES = REV / "figures"
DATA = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas")

METADATA_XLSX = PROJECT / "Human_Samples_Combined_Metadata_v3.xlsx"   # v2 (2026-10-14; Metadata_consolidation_methods.pdf) + striatal TH IHC (2026-10-20, 35a)
LEGACY_COLUMNS = ["Braak Stage"]   # legacy single-value column (tau stage for Harvard, Lewy stage for UK-BB): never use
GLIA_H5AD = DATA / "complete_glia_with_patient_groups.h5ad"   # 266,769 cells, matches Glia_OBS_1125_v2.csv
GLIA_OBS = DATA / "Glia_OBS_1125_v2.csv"
MODULES_SC = DATA / "modules_sc"
CELL_SCORES = RESULTS / "02_cell_scores" / "glia_astro_micro_cell_scores.parquet"

# Module ids used in the manuscript / multiregion analysis (analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb)
MODULES = {
    "Astrocytes": {"upr": 1, "reactive": 3, "upr_alt": [14], "reactive_alt": [4, 22]},
    "Microglia": {"upr": 9, "reactive": 5, "upr_alt": [21], "reactive_alt": [8, 15]},
}
ASTRO_UPR_SUBTYPE, ASTRO_REACTIVE_SUBTYPE = "AR1", "AR2"
from style import GROUP_COLORS  # noqa: E402  (palettes live in style.py)

# Anonymised donor codes of the manuscript (5_patient_representation_&_visualization/5_2_module_deg_analysis.ipynb, cell 6;
# N1-N4 are the donors that are neither control nor PD). Replicate label = code + region letter (e.g. C3C).
import csv as _csv
import os as _os
# The key brain-bank ID -> manuscript code is not part of the public repository (docs/DONOR_IDS.md).
# Default location: <PROJECT>/config/donor_codes.tsv (columns raw_id, code); override with PD_DONOR_CODES.
DONOR_CODES_TSV = Path(_os.environ.get("PD_DONOR_CODES", PROJECT / "config" / "donor_codes.tsv"))
if DONOR_CODES_TSV.exists():
    with open(DONOR_CODES_TSV) as _f:
        _KEY_ROWS = list(_csv.DictReader(_f, delimiter="\t"))
else:   # steps that label donors (anon/raw) raise KeyError; all other steps run
    import warnings as _w
    _w.warn(f"donor-code key not found ({DONOR_CODES_TSV}); donor labels unavailable (docs/DONOR_IDS.md)")
    _KEY_ROWS = []
ANON_DONOR_IDS = {r["raw_id"]: r["code"] for r in _KEY_ROWS if not r["code"].startswith("X")}  # X* = donors outside the study
_RAW_BY_CODE = {r["code"]: r["raw_id"] for r in _KEY_ROWS}


def raw(code):
    """Brain-bank ID of a manuscript code ('E8' -> internal table key); inverse of anon()."""
    return _RAW_BY_CODE[code]



def anon(subject):
    """Manuscript code of a donor (brain-bank ID -> 'E8'); used for every label shown in a figure or report."""
    return ANON_DONOR_IDS[str(subject)]


def anon_unit(unit, sep="_"):
    """'<brain-bank ID>_Caudate' -> 'E8_Caudate' (donor x region unit with the donor replaced by its code)."""
    subject, _, rest = str(unit).partition(sep)
    return anon(subject) + (sep + rest if rest else "")


def _to_num(s):
    return pd.to_numeric(s, errors="coerce")


def load_metadata(cohort_only=True):
    """Donor-level metadata from the updated sheet, harmonised to analysis-ready columns."""
    m = pd.read_excel(METADATA_XLSX, sheet_name=0).drop(columns=LEGACY_COLUMNS, errors="ignore")
    m["Subject"] = m["Subject ID"].astype(str)
    if cohort_only:
        m = m[m["In original 56-donor cohort"] == "Yes"].copy()
    m["condition"] = m["Disease"].astype(str).str.replace("?", "", regex=False).str.strip().map(
        {"PD": "PD", "control": "Control"})
    age_raw = m["Age"].astype(str)
    m["age_censored_90"] = age_raw.str.contains(r"\+|>")
    m["age"] = _to_num(age_raw.str.extract(r"(\d+)")[0])
    m["sex"] = m["Sex"].astype(str)
    m["pmi_h"] = _to_num(m["PMI (h)"]).replace(9999, np.nan)
    for src, dst in [("LBD Braak", "lbd_braak"), ("Thal Stage", "thal"), ("NFT Braak", "nft_braak"),
                     ("CERAD neuritic plaque score", "cerad"), ("S. Nigra Pallor", "sn_pallor"),
                     ("Age of onset", "age_onset"), ("Brain weight (g)", "brain_weight"),
                     ("LBs/Area", "lb_density"), ("LBs/Area (Pu)", "lb_density_pu"), ("LBs/Area (Cn)", "lb_density_cn"),
                     ("TH+ area % (Pu)", "th_pu"), ("TH+ area % (Cn)", "th_cn"), ("TH+ area % (mean Pu/Cn)", "th_mean")]:
        m[dst] = _to_num(m[src])
    m["disease_duration"] = _to_num(m["Disease duration"].astype(str).str.extract(r"^(\d+)")[0])
    cvd = m["Cerebrovascular Disease (y/n)"].astype(str).str.strip().str.upper()
    m["cvd"] = cvd.map({"YES": 1.0, "NO": 0.0})
    m["apoe4_carrier"] = m["APOE"].dropna().astype(int).astype(str).str.contains("4").astype(float).reindex(m.index)
    m["origin"] = m["Origin"].astype(str)
    m["consensus_lb"] = m["Lewy Body Pathology"]
    # --- sensitivity-analysis flags (never used to pre-exclude) ---
    free_text = (m[["pathology", "Observations to consider (MADRC)", "Clinical cause of death (Manchado)",
                    "Neuropathological diagnosis (Manchado)", "Non Brain Diagnosis (NIH)"]]
                 .astype(str).agg(" | ".join, axis=1).str.lower())
    m["flag_incidental_lbd_control"] = (m["condition"] == "Control") & (m["lbd_braak"] > 0)
    m["flag_dbs_or_pallidotomy"] = free_text.str.contains(r"pallidotom|\bdbs\b|deep brain stim")
    m["flag_infection_sepsis"] = free_text.str.contains(r"sepsis|pneumon|infection|urosepsis")
    m["flag_age_lt60"] = m["age"] < 60
    m["genetic_data_available"] = m["genetic_data_available"].astype(str) == "True"
    return m.set_index("Subject")


def load_cell_obs():
    """Per-cell obs for the glia object with the analysis unit added."""
    o = pd.read_csv(GLIA_OBS, low_memory=False)
    o["Subject"] = o["Subject"].astype(str)
    o["unit"] = o["Subject"] + "_" + o["Region"].astype(str)
    return o


def unit_table(obs):
    """One row per donor x region unit with cell counts per population."""
    counts = pd.crosstab(obs["unit"], obs["population"])
    meta = obs.drop_duplicates("unit").set_index("unit")[["Subject", "Region", "Condition"]]
    return meta.join(counts.add_prefix("n_")).fillna(0)


def bh(p):
    """Benjamini-Hochberg adjusted p-values (NaN-safe)."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        from statsmodels.stats.multitest import multipletests
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


COUNTS_FROM_X_POPULATIONS = ("Oligodendrocytes", "Astrocytes", "EpCs")   # layers["counts"] is wrong for these (CHANGELOG 2026-10-21, step 38)


def counts_from_lognorm(X):
    """Integer counts from X = log1p(normalize_total(counts)): per cell, expm1(X) divided by its smallest non-zero value
    (the smallest count of a nucleus is 1). Returns (csr counts, max deviation from integer before rounding)."""
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float64, copy=True)
    X.sort_indices()
    n = np.diff(X.indptr)
    d = np.expm1(X.data)
    if X.nnz:
        starts = X.indptr[:-1][n > 0].astype(np.int64)
        mins = np.ones(X.shape[0])
        mins[n > 0] = np.minimum.reduceat(d, starts)
        d /= np.repeat(mins, n)
    dev = float(np.abs(d - np.round(d)).max()) if X.nnz else 0.0
    X.data = np.round(d)
    return X.astype(np.float32), dev


def glia_counts(sub, max_dev=0.05):
    """Raw counts (csr, cells x genes) of an in-memory slice of GLIA_H5AD: layers['counts'], except for the cells of
    COUNTS_FROM_X_POPULATIONS, whose counts are rebuilt from X (counts_from_lognorm)."""
    import scipy.sparse as sp
    bad = sub.obs["population"].astype(str).isin(COUNTS_FROM_X_POPULATIONS).values
    if not bad.any():
        return sp.csr_matrix(sub.layers["counts"], dtype=np.float32)
    R, dev = counts_from_lognorm(sub.X[np.where(bad)[0]])
    assert dev < max_dev, f"X does not invert to integer counts (max deviation {dev:.3g})"
    if bad.all():
        return R
    good = np.where(~bad)[0]
    C = sp.vstack([sp.csr_matrix(sub.layers["counts"][good], dtype=np.float32), R], format="csr")
    order = np.empty(sub.n_obs, np.int64)
    order[np.concatenate([good, np.where(bad)[0]])] = np.arange(sub.n_obs)
    return C[order]


# Manuscript palettes: defined once in style.py (re-exported here for older imports).
from style import (SUBTYPE_COLORS, POPULATION_COLORS, CONDITION_COLORS, CONDITION_COLORS_UMAP,  # noqa: E402,F401
                   SPATIAL_GROUP_COLORS, REGION_COLORS_FULLARD)
GROUP_COLORS_PAPER = {k: GROUP_COLORS[k] for k in ("Reactive", "UPR", "Other")}
