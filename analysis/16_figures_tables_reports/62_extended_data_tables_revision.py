"""62. Revised set of Supplementary Tables (1-21; formerly "Extended Data Tables") for the revision, one Excel file per table.

Same layout as scripts 33 / 33b / 33c: every file starts with a "Legend" sheet (title, description, how the table was
generated, the figure panels it supports, source files, one line per sheet and column definitions), followed by data
sheets with descriptive names (<= 31 characters). A master index (Extended_Data_Tables_index.xlsx) lists every file,
sheet and its size.

 1      Study cohort: rebuilt (no raw Subject IDs; Xenium-only donors N1-N4; Xenium regions; snRNA-seq group per region,
        donor-level group, Xenium spatial group per section; striatal TH IHC; genetics from script 39 with "not assessed"
        kept distinct from negative). Samples_by_bank_sex_region recomputed on donor x region samples.
 2-12   Copied from deliverables/Extended_Data_Tables/ with unchanged data cells, except: truncated sheet names fixed
        (A0r/SVZCs_mar/MH-HSP_ma/DAM_marke), donor-group sheet names of Table 10 in manuscript wording, the matching
        legend text, and the raw donor IDs of the two Xenium sheets of Table 11 replaced by manuscript codes.
 13-20  New tables from results/ (see TABLES below and deliverables/Extended_Data_Tables_docs/history/revision_step_table_2026.md).

Donors appear only as manuscript codes (common.anon / anon_unit); labels in manuscript wording (UPR -> UPR-high,
group "Other" -> Homeostatic) wherever the label means the donor group. Input folders are read only.
Output: revision/deliverables/Supplementary_Tables_revision/ (legend sheets: Description, Methods, Supports; source files stay in this code)
Run   : srun -n 1 -p cpu_p --qos cpu_normal -c 2 --mem 32G -t 01:00:00 \
            ~/miniconda3/envs/rapids_singlecell/bin/python analysis/16_figures_tables_reports/62_extended_data_tables_revision.py
"""
import datetime as dt
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import ANON_DONOR_IDS, DATA, PROJECT, RESULTS, REV, anon, anon_unit, load_metadata  # noqa: E402
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)

OLD = REV / "deliverables" / "Extended_Data_Tables"
OUT = REV / "deliverables" / "Supplementary_Tables_revision"
OUT.mkdir(parents=True, exist_ok=True)
R = RESULTS
SCENIC = DATA / "scenic_revision"
PANEL = PROJECT / "xenium_panel" / "Z3DREH_hBrain_366g_gene_panel_FINAL_LIST.xlsx"
NEUR_XLSX = REV / "inputs" / "neuronal_mast" / "MAST_DEGs_neuronal_types.xlsx"
COUNTS_FIX_DATE = dt.datetime(2026, 10, 21)   # astrocyte layers['counts'] found corrupt; analyses before this date used it
NOTES = []          # skipped / needs-decision items, written to the README by hand from the log
INDEX = []

# ----------------------------------------------------------------------------------------------- helpers
RAW_IDS = sorted(ANON_DONOR_IDS, key=len, reverse=True)
ID_RE = re.compile(r"(?<![A-Za-z0-9.])(" + "|".join(RAW_IDS) + r")(?![0-9.])")
ID_COLS = {"Subject", "subject", "sample", "donor", "Subject ID", "unit", "replicate", "subset", "code"}


def anon_text(v):
    """Replace raw donor IDs inside a string by their manuscript code ('<ID>_Caudate' -> 'E8_Caudate', '<ID>C' -> 'A2C')."""
    if isinstance(v, str):
        return ID_RE.sub(lambda m: anon(m.group(1)), v)
    if isinstance(v, (int, np.integer)) and str(v) in ANON_DONOR_IDS:
        return anon(str(v))
    if isinstance(v, float) and v == v and v.is_integer() and str(int(v)) in ANON_DONOR_IDS:
        return anon(str(int(v)))
    return v


def anon_cols(df, cols=None):
    """Anonymise donor IDs in the ID-bearing columns (default: columns named like ID_COLS)."""
    df = df.copy()
    for c in (cols if cols is not None else [c for c in df.columns if c in ID_COLS]):
        df[c] = df[c].map(anon_text)
    return df


GROUP_LAB = {"UPR": "UPR-high", "Other": "Homeostatic"}


def relabel_values(df, cols):
    df = df.copy()
    for c in cols:
        df[c] = df[c].replace(GROUP_LAB)
    return df


def relabel_text(s):
    """Token-wise UPR -> UPR-high and Other -> Homeostatic (for strings/column names where 'Other' is the donor group)."""
    if not isinstance(s, str):
        return s
    s = re.sub(r"(?<![A-Za-z])UPR(?![A-Za-z-])", "UPR-high", s)
    return re.sub(r"(?<![A-Za-z])Other(?![A-Za-z])", "Homeostatic", s)


def relabel_columns(df):
    return df.rename(columns={c: relabel_text(c) for c in df.columns})


def st(v):
    """'Extended Data Table(s)' -> 'Supplementary Table(s)' in any output string (figures keep 'Extended Data Fig.')."""
    return v.replace("Extended Data Table", "Supplementary Table") if isinstance(v, str) else v


def csv(path, **kw):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, **kw)


def mtime(path):
    return dt.datetime.fromtimestamp(Path(path).stat().st_mtime)


def note(kind, text):
    NOTES.append((kind, text))
    print(f"[{kind}] {text}", flush=True)


def clean(x):
    if x is None:
        return None
    if isinstance(x, float) and x != x:
        return None
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if hasattr(x, "item") and not isinstance(x, str):
        try:
            x = x.item()
        except (ValueError, AttributeError):
            pass
    if isinstance(x, float) and (x == float("inf") or x == float("-inf")):
        return str(x)
    return x


# Column glossary shared by all new tables (sheet-specific definitions given in TABLE specs override these)
GLOSSARY = {
    "donor": "Donor (manuscript code: A1-F6 snRNA-seq cohort, N1-N4 Xenium-only donors).",
    "sample": "Donor x region sample (manuscript donor code + region).",
    "region": "Striatal region (Caudate, Putamen) or, for external cohorts, the region given by the dataset.",
    "Region": "Striatal region.", "condition": "PD or Control.", "Condition": "PD or Control.",
    "population": "Major cell population.", "subpopulation": "Subpopulation (state) within the population.",
    "celltype": "Cell type.", "cell_type": "Cell type.", "dataset": "Dataset / cohort.",
    "n": "Number of observations in the test.", "n_pd": "Number of PD samples/donors.", "n_ctrl": "Number of control samples/donors.",
    "p": "Nominal p value.", "q": "Benjamini-Hochberg adjusted p value (FDR).", "q_bh": "Benjamini-Hochberg adjusted p value (FDR).",
    "q_BH": "Benjamini-Hochberg adjusted p value (FDR) over all tests of the sheet.", "p_mwu": "Two-sided Mann-Whitney U p value.",
    "rho": "Spearman correlation coefficient.", "spearman_rho": "Spearman correlation coefficient.",
    "gene": "Gene symbol.", "Gene": "Gene symbol.", "module": "Gene module (Hotspot module id in brackets).",
    "program": "Donor program (UPR-high or Reactive).", "programme": "Donor program (UPR or Reactive).",
    "score": "Program score (score_upr / score_reactive: module score of the UPR / Reactive module; m22 = alternative astrocyte Reactive module).",
    "variable": "Clinical or neuropathological variable tested.", "subset": "Samples or donors included in the test.",
    "contrast": "Comparison tested (group a vs group b).", "comparison": "Comparison tested.",
    "frac_pd_above_ctrl_p90": "Fraction of PD samples/donors above the 90th percentile of the controls (upper-tail test).",
    "mean_diff_z": "Difference of the mean z-scored pseudobulk module score, PD minus control.",
    "median_pd": "Median in PD.", "median_ctrl": "Median in controls.", "median_PD": "Median in PD.",
    "n_donors": "Number of donors.", "n_units": "Number of donor x region samples.", "view": "MOFAcell view (cell population).",
    "factor": "MOFAcell factor.", "regulon": "SCENIC regulon (transcription factor).", "TF": "Transcription factor.",
    "lineage": "Glial lineage of the SCENIC run.", "q_bh_within_column_region": "BH q within stage column and region.",
}


def write_sheet(wb, name, df):
    assert len(name) <= 31 and not re.search(r"[\[\]:*?/\\]", name), name
    ws = wb.create_sheet(name)
    ws.append([st(str(c)) for c in df.columns])
    for row in df.itertuples(index=False):
        ws.append([st(clean(x)) for x in row])
    for c in ws[1]:
        c.font = Font(bold=True)
    ws.freeze_panes = "A2"
    from openpyxl.utils import get_column_letter
    for i in range(1, min(ws.max_column, 60) + 1):
        ws.column_dimensions[get_column_letter(i)].width = 16
    return ws


def save_table(number, title, fname, text, how, supports, sources, sheets, descr, cols=None):
    """New table: Legend + data sheets. sheets: {name: df}; descr: {name: text}; cols: {name: {column: definition}}."""
    cols = cols or {}
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Legend"
    ws["A1"] = f"Supplementary Table {number}. {title}"
    ws["A1"].font = Font(bold=True, size=13)
    r = 3
    for k, v in [("Description", text), ("Methods", how), ("Supports", supports)]:   # sources: kept in the code only
        ws.cell(r, 1, k).font = Font(bold=True)
        ws.cell(r, 2, st(v)).alignment = Alignment(wrap_text=True, vertical="top")
        r += 1
    r += 1
    ws.cell(r, 1, "Sheet").font = Font(bold=True)
    ws.cell(r, 2, "Content").font = Font(bold=True)
    for name in sheets:
        r += 1
        ws.cell(r, 1, name)
        ws.cell(r, 2, st(descr[name])).alignment = Alignment(wrap_text=True, vertical="top")
    r += 2
    ws.cell(r, 1, "Column definitions").font = Font(bold=True)
    r += 1
    for h, c in zip(["Sheet", "Column", "Definition"], [1, 2, 3]):
        ws.cell(r, c, h).font = Font(bold=True)
    missing = []
    for name, df in sheets.items():
        for col in df.columns:
            d = cols.get(name, {}).get(col) or GLOSSARY.get(col)
            if d is None:
                missing.append(f"{name}:{col}")
                continue
            r += 1
            ws.cell(r, 1, name)
            ws.cell(r, 2, str(col))
            ws.cell(r, 3, st(d)).alignment = Alignment(wrap_text=True, vertical="top")
    if missing:
        print(f"  table {number}: {len(missing)} columns without definition: {missing[:40]}", flush=True)
    ws.column_dimensions["A"].width = 30
    ws.column_dimensions["B"].width = 100
    ws.column_dimensions["C"].width = 90
    for name, df in sheets.items():
        write_sheet(wb, name, df)
    f = OUT / f"{fname}.xlsx"
    wb.save(f)
    print(f"{f.name}: {len(sheets)} sheets, {f.stat().st_size / 1e6:.2f} MB", flush=True)
    for name, df in sheets.items():
        INDEX.append(dict(table=f"Supplementary Table {number}", title=title, file=f.name, sheet=name,
                          n_rows=len(df), n_columns=df.shape[1], content=st(descr[name]), supports=st(supports)))


# ----------------------------------------------------------------------------------------------- Table 1
def table1():
    cls = csv(R / "03_classification" / "donor_group_classification_revision.csv")
    old = csv(R / "01_metadata" / "extended_data_table1_donors.csv", dtype={"Subject": str})
    gen = csv(R / "39_genetics" / "donor_genetics.csv", dtype={"Subject": str})
    xen = csv(R / "50_fig1fgh" / "fig1g_domain_pct_per_sample.csv", dtype={"sample": str})[["code", "condition", "Region", "sample"]]
    m = load_metadata(cohort_only=False)
    codes = {v: k for k, v in ANON_DONOR_IDS.items()}
    subjects = [codes[c] for c in ANON_DONOR_IDS.values()]
    snrna = set(old.Subject)
    xen_subj = set(xen["sample"])
    missing = [s for s in subjects if s not in m.index]
    assert not missing, missing
    md = m.loc[subjects]

    d = pd.DataFrame(index=subjects)
    d["donor"] = [anon(s) for s in subjects]
    d["cohort"] = ["snRNA-seq and Xenium" if (s in snrna and s in xen_subj) else "snRNA-seq only" if s in snrna
                   else "Xenium only (excluded from Xenium PD vs control and spatial donor-group analyses)" for s in subjects]
    base_cols = ["condition", "origin", "age", "age_censored_90", "sex", "pmi_h", "lbd_braak", "consensus_lb", "thal", "nft_braak",
                 "cerad", "NIA-AA overall", "cvd", "APOE", "sn_pallor", "age_onset", "disease_duration", "lb_density"]
    for c in base_cols:
        d[c] = md[c].values
    # consistency check against the table of script 01 for the 56 snRNA-seq donors
    o = old.set_index("Subject")
    for c in base_cols:
        a, b = d.loc[o.index, c], o[c]
        diff = [(s, a[s], b[s]) for s in o.index if not ((pd.isna(a[s]) and pd.isna(b[s])) or str(a[s]) == str(b[s])
                                                          or (pd.notna(pd.to_numeric(a[s], errors="coerce")) and pd.to_numeric(a[s], errors="coerce") == pd.to_numeric(b[s], errors="coerce")))]
        if diff:
            print(f"  table 1: column {c} differs from results/01_metadata for {len(diff)} donors: {[(anon(x), y, z) for x, y, z in diff[:5]]}")
    d["regions_snrna"] = [o.loc[s, "regions_snrna"] if s in o.index else None for s in subjects]
    xr = xen.groupby("sample").Region.apply(lambda x: ",".join(sorted(set(x))))
    d["regions_xenium"] = [xr.get(s) for s in subjects]
    # striatal TH immunohistochemistry (metadata v3, script 35a)
    d["TH_pos_area_pct_putamen"] = md["th_pu"].values
    d["TH_pos_area_pct_caudate"] = md["th_cn"].values
    d["TH_pos_area_pct_mean"] = md["th_mean"].values
    # donor groups
    for reg in ["Caudate", "Putamen"]:
        g = cls[cls.region == reg].set_index("donor")
        d[f"snRNA_group_{reg.lower()}"] = [g.snRNA_group.get(c, "not profiled") if (s in snrna) else None for s, c in zip(subjects, d.donor)]
        vals = []
        for s, c in zip(subjects, d.donor):
            if s not in xen_subj:
                vals.append(None)
            elif reg not in str(xr.get(s, "")):
                vals.append("not profiled")
            elif s not in snrna:
                vals.append("not grouped (Xenium-only donor)")
            else:
                v = g.xenium_spatial_group.get(c)
                assert isinstance(v, str), (c, reg, v)
                vals.append(v)
        d[f"xenium_spatial_group_{reg.lower()}"] = vals
    dg = cls.drop_duplicates("donor").set_index("donor").snRNA_donor_group
    d["snRNA_donor_group"] = [dg.get(c) if s in snrna else None for s, c in zip(subjects, d.donor)]
    # genetics (script 39, corrected 2026-10-22)
    g = gen.set_index("Subject")
    gmap = {"wgs": "WGS_available", "nba": "NBA_panel_available", "lrrk2_array": "LRRK2_SNP_array_available",
            "GBA1": "GBA1_status", "LRRK2": "LRRK2_status", "SNCA": "SNCA_status", "LRRK2_variants": "LRRK2_rare_variants",
            "LRRK2_array_het": "LRRK2_array_heterozygous_calls", "other_rare_variants": "other_rare_variants",
            "PRKN_pathogenic": "PRKN_pathogenic_variant", "nih_genetic_diagnosis": "NIH_reported_genetic_diagnosis"}
    for src, dst in gmap.items():
        vals = []
        for s in subjects:
            if s in g.index:
                vals.append(g.loc[s, src])
            else:   # Xenium-only donors: no genetic data in the metadata (genetic_data_available False)
                assert not bool(md.loc[s, "genetic_data_available"]), s
                vals.append({"GBA1": "not assessed", "LRRK2": "not assessed", "SNCA": "not assessed",
                             "wgs": False, "nba": False, "lrrk2_array": False, "PRKN_pathogenic": "not assessed"}.get(src))
        d[dst] = vals
    for c in ["flag_incidental_lbd_control", "flag_dbs_or_pallidotomy", "flag_infection_sepsis", "flag_age_lt60"]:
        d[c] = md[c].values
    d["notes"] = [("Xenium-only Harvard control with Alzheimer's disease co-pathology (Thal " + str(int(md.loc[s, 'thal'])) +
                   "; ADNC in the brain-bank report); no Lewy pathology") if s not in snrna else None for s in subjects]
    order = {c: i for i, c in enumerate(["A", "B", "C", "D", "E", "F", "N"])}
    d["_k"] = [(order[c[0]], int(c[1:])) for c in d.donor]
    d = d.sort_values("_k").drop(columns="_k").reset_index(drop=True)
    assert not d.donor.duplicated().any() and len(d) == 60

    # Samples by brain bank, sex and region (donor x region snRNA-seq samples)
    u = csv(R / "03_classification" / "unit_classification_all_schemes.csv", dtype={"Subject": str})
    ncols = [c for c in u.columns if c.startswith("n_") and c not in ("n_votes", "n_AR1", "n_AR2")]
    u["n_nuclei"] = u[ncols].sum(axis=1)
    u["origin"] = u.Subject.map(m.origin)
    u["age_lab"] = u.Subject.map(lambda s: m.loc[s, "age"])
    u["cens"] = u.Subject.map(lambda s: bool(m.loc[s, "age_censored_90"]))
    rows = []
    for (o_, sx, reg), x in u.groupby(["origin", "sex", "Region"]):
        mx = x.age_lab.max()
        rows.append({"Brain bank": o_, "Sex": {"M": "male", "F": "female"}.get(sx, sx), "Region": reg,
                     "Number of samples (donor x region)": len(x), "Number of donors": x.Subject.nunique(),
                     "Age range (years)": f"{int(x.age_lab.min())} - {int(mx)}{'+' if x[x.age_lab == mx].cens.any() else ''}",
                     "Number of nuclei": int(x.n_nuclei.sum())})
    sb = pd.DataFrame(rows)
    assert sb["Number of nuclei"].sum() == 266769, sb["Number of nuclei"].sum()
    oldsb = pd.read_excel(OLD / "ED_Table_01_Study_cohort.xlsx", sheet_name="Samples_by_bank_sex_region")
    if oldsb["Number of samples"].sum() != sb["Number of samples (donor x region)"].sum():
        note("changed", f"Table 1 Samples_by_bank_sex_region recomputed on donor x region samples: {sb['Number of samples (donor x region)'].sum()} samples "
                        f"(previous sheet: {oldsb['Number of samples'].sum()}, apparently 10x libraries; nuclei per row identical, total 266,769).")

    # Xenium sections
    xs = xen.copy()
    cl = cls.set_index(["donor", "region"]).xenium_spatial_group
    xs["section"] = xs["code"]
    xs["donor"] = xs["sample"].map(anon)
    xs["in_spatial_group_analysis"] = ~xs["sample"].isin(set(xs["sample"]) - snrna)
    xs["xenium_spatial_group"] = [cl.get((dn, rg)) if ok else "not grouped (Xenium-only donor)" for dn, rg, ok in zip(xs.donor, xs.Region, xs.in_spatial_group_analysis)]
    xs = xs[["section", "donor", "Region", "condition", "in_spatial_group_analysis", "xenium_spatial_group"]].rename(columns={"Region": "region"})
    assert len(xs) == 48 and xs.xenium_spatial_group.notna().all()

    sheets = {"Donor_metadata": d, "Samples_by_bank_sex_region": sb, "Xenium_sections": xs}
    descr = {"Donor_metadata": "One row per donor (60): the 56 donors of the snRNA-seq cohort (A1-F6; 20 of them also profiled by Xenium) and the four Xenium-only donors N1-N4. Clinical and neuropathological variables, regions profiled, donor groups, striatal TH immunohistochemistry and genetic screening.",
             "Samples_by_bank_sex_region": "snRNA-seq: number of donor x region samples and donors, age range and number of nuclei by brain bank, sex and region (107 samples, 266,769 nuclei).",
             "Xenium_sections": "The 48 Xenium sections (24 donors x 2 regions; section code = donor code + C/P) with the spatial donor group (GloScope Leiden cluster) of each section."}
    c1 = {
        "cohort": "Technologies the donor was profiled with.", "origin": "Brain bank (Harvard = MADRC; NIH; UK-BB = Parkinson's UK Brain Bank).",
        "age": "Age at death (years); 89+ / >=90 coded as 89 / 90.", "age_censored_90": "True if the age is censored (89+ or >=90).",
        "sex": "Sex (M/F) as recorded by the brain bank.", "pmi_h": "Post-mortem interval (h).",
        "regions_snrna": "Regions profiled by snRNA-seq.", "regions_xenium": "Regions profiled by Xenium.",
        "lbd_braak": "Lewy body Braak stage (LBD Braak column; blank = not staged).", "consensus_lb": "Lewy body pathology type (consensus).",
        "thal": "Thal amyloid phase.", "nft_braak": "Braak neurofibrillary tangle stage.", "cerad": "CERAD neuritic plaque score.",
        "NIA-AA overall": "NIA-AA AD neuropathologic change (overall).", "cvd": "Cerebrovascular disease (1 yes, 0 no).",
        "APOE": "APOE genotype (e.g. 33 = e3/e3).", "sn_pallor": "Substantia nigra pallor / depigmentation score.",
        "age_onset": "Age at PD onset (years).", "disease_duration": "Disease duration (years).",
        "lb_density": "Lewy bodies per area (LBs/Area, striatum).",
        "TH_pos_area_pct_putamen": "Striatal TH immunohistochemistry: TH+ area (%) in the putamen ROI (16 Harvard donors; Barba-Reyes et al.).",
        "TH_pos_area_pct_caudate": "TH+ area (%) in the caudate ROI.", "TH_pos_area_pct_mean": "Mean of putamen and caudate TH+ area (%).",
        "snRNA_group_caudate": "snRNA-seq donor group of the caudate sample (final consensus group, Extended Data Table 13): UPR-high, Reactive, Homeostatic, Borderline or Unclassified; 'not profiled' if the region was not sequenced.",
        "snRNA_group_putamen": "snRNA-seq donor group of the putamen sample.",
        "snRNA_donor_group": "Donor-level snRNA-seq group (UPR-high if any region is UPR-high, else Reactive if any region is Reactive, else Homeostatic; Unclassified if no region is classified).",
        "xenium_spatial_group_caudate": "Xenium spatial donor group of the caudate section (GloScope Leiden cluster: Homeostatic 1, Homeostatic 2, Reactive, UPR-high).",
        "xenium_spatial_group_putamen": "Xenium spatial donor group of the putamen section.",
        "WGS_available": "Whole-genome sequencing available.", "NBA_panel_available": "NeuroBooster array (NBA) genotypes available.",
        "LRRK2_SNP_array_available": "LRRK2 5-SNP array genotypes available.",
        "GBA1_status": "GBA1 status: 'not assessed' (no WGS or NBA data) is distinct from 'non-carrier' (assessed, no variant; source in brackets).",
        "LRRK2_status": "LRRK2 status: not assessed / non-carrier (WGS: full gene; G2019S: array or NBA) / rare variant (VUS).",
        "SNCA_status": "SNCA status: not assessed / no point variant (WGS). Copy-number changes were not assessed.",
        "LRRK2_rare_variants": "LRRK2 rare coding variants (WGS).", "LRRK2_array_heterozygous_calls": "Heterozygous calls of the LRRK2 SNP array (ClinVar class in brackets).",
        "other_rare_variants": "Other rare coding variants in PD/neurodegeneration genes (WGS; ClinVar class in brackets).",
        "PRKN_pathogenic_variant": "Heterozygous pathogenic PRKN variant.", "NIH_reported_genetic_diagnosis": "Genetic diagnosis reported by the NIH brain bank.",
        "flag_incidental_lbd_control": "Sensitivity flag: control with Lewy pathology (incidental LBD).",
        "flag_dbs_or_pallidotomy": "Sensitivity flag: deep brain stimulation or pallidotomy.", "flag_infection_sepsis": "Sensitivity flag: infection or sepsis at death.",
        "flag_age_lt60": "Sensitivity flag: age < 60 years.", "notes": "Notes."}
    cols = {"Donor_metadata": c1,
            "Samples_by_bank_sex_region": {"Brain bank": "Brain bank.", "Sex": "Sex.", "Region": "Region.",
                                           "Number of samples (donor x region)": "Number of donor x region snRNA-seq samples.",
                                           "Number of donors": "Number of donors.", "Age range (years)": "Age range of the donors ('+' = censored at 89/90).",
                                           "Number of nuclei": "Number of nuclei in the snRNA-seq glia/non-neuronal dataset."},
            "Xenium_sections": {"section": "Section code (donor code + C caudate / P putamen).", "condition": "PD or Control (N1-N4: Xenium-only controls).",
                                "in_spatial_group_analysis": "Section included in the GloScope spatial donor-group analysis (N1-N4 excluded).",
                                "xenium_spatial_group": "Spatial donor group (GloScope Leiden cluster: 0 Homeostatic 1, 1 Reactive, 2 Homeostatic 2, 3 UPR-high)."}}
    save_table(1, "Study cohort", "Supplementary_Table_01_Study_cohort",
               "Donors and samples of the study: clinical and neuropathological variables, regions profiled by snRNA-seq and Xenium, the donor groups assigned from the snRNA-seq data (per region and per donor) and from the Xenium data (per section), striatal tyrosine hydroxylase (TH) immunohistochemistry and genetic screening. Donors are shown by their manuscript codes only.",
               "Clinical and neuropathological data from the brain-bank records (MADRC, NIH NeuroBioBank, Parkinson's UK Brain Bank). snRNA-seq groups: final consensus group of the classification (Extended Data Table 13). Xenium groups: GloScope Leiden clusters of the 40 study-cohort sections. TH: QuPath TH+ area of one region of interest per region. Genetics: brain-bank whole-genome sequencing, NeuroBooster array (NBA) and LRRK2 SNP array; 'not assessed' means no data for that gene, not a negative result.",
               "Fig. 1A, Extended Data Fig. 1; donor groups: Fig. 4; TH: Response to reviewer 1, comment 10; genetics: Response to reviewer 2, comment 1",
               "results/01_metadata/extended_data_table1_donors.csv; results/03_classification/donor_group_classification_revision.csv; results/03_classification/unit_classification_all_schemes.csv; results/39_genetics/donor_genetics.csv; results/50_fig1fgh/fig1g_domain_pct_per_sample.csv; Human_Samples_Combined_Metadata_v3.xlsx",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Tables 2-12 (copies)
RENAME = {
    3: {"A0r_markers": "A0_markers", "SVZCs_mar_markers": "SVZCs_markers"},
    6: {"MH-HSP_ma_markers": "MH-HSP_markers", "DAM_marke_markers": "DAM_markers"},
    10: {"LIANA_group_UPR": "LIANA_UPR-high", "LIANA_group_Reactive": "LIANA_Reactive", "LIANA_group_Other": "LIANA_Homeostatic",
         "Differential_UPR_vs_Other": "Diff_UPR-high_vs_Homeostatic", "Differential_Reactive_vs_Other": "Diff_Reactive_vs_Homeostatic"},
}
LEGEND_TEXT = {   # exact replacements in the legend cells (sheet names + donor-group wording)
    10: [("between all subpopulations in group_UPR.", "between all subpopulations in UPR-high samples."),
         ("between all subpopulations in group_Reactive.", "between all subpopulations in Reactive samples."),
         ("between all subpopulations in group_Other.", "between all subpopulations in Homeostatic samples."),
         ("(UPR vs Other)", "(UPR-high vs Homeostatic)"), ("(Reactive vs Other)", "(Reactive vs Homeostatic)")],
    12: [("UPR-associated, Reactive and Other donor groups", "UPR-high, Reactive and Homeostatic donor groups"),
         ("(UPR-associated, Reactive or Other donor group;", "(UPR-high, Reactive or Homeostatic donor group;"),
         ("UPR vs rest and Reactive vs rest", "UPR-high vs rest and Reactive vs rest")],
}


def copy_tables():
    idx = pd.read_excel(OLD / "Extended_Data_Tables_index.xlsx")
    for t in range(2, 13):
        f = next(OLD.glob(f"ED_Table_{t:02d}_*.xlsx"))
        wb = openpyxl.load_workbook(f)
        ren = RENAME.get(t, {})
        for old_name, new_name in ren.items():
            wb[old_name].title = new_name
        lg = wb["Legend"]
        n_rep = 0
        for row in lg.iter_rows():
            for c in row:
                if isinstance(c.value, str):
                    v = c.value
                    if c.column == 1 and v in ren:
                        v = ren[v]
                    for a, b in ren.items():          # "Sheets" line of tables 3 and 6
                        v = re.sub(rf"(?<![\w-]){re.escape(a)}(?![\w-])", b, v) if c.column == 2 and ";" in v else v
                    for a, b in LEGEND_TEXT.get(t, []):
                        v = v.replace(a, b)
                    v = st(v)
                    if v != c.value:
                        n_rep += 1
                        c.value = v
        # Table 11: raw donor IDs in the Xenium sheets -> manuscript codes
        n_anon = 0
        for ws in wb.worksheets[1:]:
            hdr = [c.value for c in ws[1]]
            idcols = [i for i, h in enumerate(hdr) if h in ("replicate", "sample", "Subject", "donor", "unit")]
            if not idcols:
                continue
            for row in ws.iter_rows(min_row=2):
                for i in idcols:
                    new = anon_text(row[i].value)
                    if new != row[i].value:
                        row[i].value = new
                        n_anon += 1
        out = OUT / f.name.replace("ED_Table_", "Supplementary_Table_")
        wb.save(out)
        sub = idx[idx.file == f.name]  # old index uses old file names
        names = wb.sheetnames[1:]
        title = sub.title.iloc[0]
        supports = sub.supports.iloc[0]
        for nm in names:
            ws = wb[nm]
            INDEX.append(dict(table=f"Supplementary Table {t}", title=title, file=out.name, sheet=nm, n_rows=ws.max_row - 1,
                              n_columns=ws.max_column, supports=st(supports)))
        print(f"{f.name}: copied; {len(names)} sheets; renamed {ren or '-'}; legend cells edited {n_rep}; donor IDs anonymised {n_anon}; "
              f"{out.stat().st_size / 1e6:.2f} MB", flush=True)
        if n_anon:
            note("changed", f"Table {t}: {n_anon} raw donor IDs (Xenium replicate/sample columns) replaced by manuscript codes.")


# ----------------------------------------------------------------------------------------------- Table 13
def table13():
    cls = csv(R / "03_classification" / "donor_group_classification_revision.csv")
    cls = cls.drop(columns=["v1_donor_label_original_submission"])
    u = csv(R / "03_classification" / "unit_classification_all_schemes.csv", dtype={"Subject": str})
    u.insert(0, "sample", u.unit.map(anon_unit))
    u.insert(1, "donor", u.Subject.map(anon))
    u = u.drop(columns=["unit", "Subject"])
    lab = ["S0_original", "S1_grid_modal", "S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial", "S5_scores_astro",
           "S5b_scores_astro_m22", "S5c_scores_micro", "S6_multicellular", "S8_bootstrap", "consensus", "final_group"]
    u = relabel_values(u, lab)
    u = u.rename(columns={"S8_p_Other": "S8_p_Homeostatic", "S8_p_UPR": "S8_p_UPR-high"})
    th = csv(R / "03_classification" / "thresholds_used.csv").rename(columns={"Unnamed: 0": "threshold", "value": "value"})
    thd = {"S0": "Original rule: fraction of AR1 (then AR2) astrocytes above which a sample is UPR-high (Reactive).",
           "S3a_AR1": "S3a: 90th percentile of the control AR1 fraction.", "S3a_AR2": "S3a: 90th percentile of the control AR2 fraction.",
           "S3b_AR1": "S3b: GMM threshold on log10(AR1 fraction + 0.005).", "S3b_AR2": "S3b: GMM threshold on log10(AR2 fraction + 0.005).",
           "S4_rate_AR1": "S4: background AR1 rate of the binomial test.", "S4_rate_AR2": "S4: background AR2 rate of the binomial test.",
           "S5_scores_astro_upr": "S5: GMM threshold of the sample-mean astrocyte UPR score (module 1).",
           "S5_scores_astro_reactive": "S5: GMM threshold of the sample-mean astrocyte Reactive score (module 3).",
           "S5b_scores_astro_m22_upr": "S5b: GMM threshold of the astrocyte UPR score (module 1).",
           "S5b_scores_astro_m22_reactive": "S5b: GMM threshold of the astrocyte Reactive score (alternative module 22).",
           "S5c_scores_micro_upr": "S5c: GMM threshold of the microglia UPR score (module 9).",
           "S5c_scores_micro_reactive": "S5c: GMM threshold of the microglia Reactive score (module 5)."}
    th["definition"] = th.threshold.map(thd)
    pe = csv(R / "03_classification" / "pd_enrichment_by_group.csv")
    pe = relabel_values(pe, ["group"]).rename(columns={"n_other_PD": "n_homeostatic_PD", "n_other_Ctrl": "n_homeostatic_Ctrl"})
    sheets = {"Sample_classification": cls, "All_schemes_detail": u, "Thresholds": th, "PD_enrichment_by_group": pe}
    descr = {"Sample_classification": "One row per donor x region snRNA-seq sample (107): AR1/AR2 percentages, the original rule (S0), the seven astrocyte-based votes, consensus, agreement, final snRNA-seq group, reason for Unclassified, microglia (S5c) and multicellular (S6) checks, donor-level group and Xenium spatial group.",
             "All_schemes_detail": "All classification schemes (S0-S8) with the quantities they use (cell counts per population, AR1/AR2 fractions, module scores, S4 q values, S6 z scores, S8 bootstrap probabilities), consensus, agreement, final group and sensitivity flags.",
             "Thresholds": "Thresholds used by the schemes.",
             "PD_enrichment_by_group": "PD enrichment of each program per scheme and sensitivity subset: odds ratio (Fisher) of PD vs control for UPR-high vs Homeostatic and Reactive vs Homeostatic samples, tested separately (the other program and Mixed left out)."}
    vote = "Vote of scheme {}: UPR-high, Reactive, Homeostatic, Mixed or Unclassified."
    cols = {"Sample_classification": {
        "sex": "Sex.", "age": "Age at death (years).", "brain_bank": "Brain bank.", "in_snRNA": "Sample profiled by snRNA-seq.",
        "n_astrocytes": "Number of astrocyte nuclei (SVZCs included).", "n_microglia": "Number of microglia nuclei.",
        "pct_AR1": "AR1 astrocytes, % of astrocytes.", "pct_AR2": "AR2 astrocytes, % of astrocytes.",
        "snRNA_original_rule_S0": "Original rule (S0): AR1 > 10% -> UPR-high, else AR2 > 10% -> Reactive, else Homeostatic.",
        "vote_S2_order_free": vote.format("S2 (10% rule, order-free; both > 10% = Mixed)"), "vote_S3a_ctrl90": vote.format("S3a (control 90th percentile)"),
        "vote_S3b_gmm": vote.format("S3b (Gaussian mixture on log fractions)"), "vote_S4_binomial": vote.format("S4 (binomial test against a 5% background)"),
        "vote_S8_bootstrap": vote.format("S8 (bootstrap of nuclei)"), "vote_S5_scores_astro": vote.format("S5 (astrocyte module scores, m1/m3)"),
        "vote_S5b_scores_astro_m22": vote.format("S5b (astrocyte module scores, m1/m22)"),
        "snRNA_consensus": "Majority label of the seven astrocyte-based votes.", "n_votes": "Number of votes.",
        "n_schemes_agreeing": "Number of votes equal to the consensus.", "agreement": "Fraction of votes equal to the consensus.",
        "snRNA_group": "Final snRNA-seq group: consensus if agreement >= 2/3, Borderline otherwise; Unclassified if < 30 astrocytes.",
        "unclassified_reason": "Why the sample is Unclassified.", "microglia_check_S5c": "Microglia-only call (S5c; validation, not voting).",
        "multicellular_check_S6": "Concordant astrocyte + microglia call (S6; validation, not voting; Uncertain = discordant).",
        "snRNA_donor_group": "Donor-level group (any region UPR-high -> UPR-high, else any Reactive -> Reactive, else Homeostatic).",
        "in_xenium": "Region profiled by Xenium.", "xenium_spatial_group": "Xenium spatial donor group of the section (GloScope Leiden cluster)."},
        "All_schemes_detail": {
            **{f"n_{p}": f"Number of {p} nuclei in the sample." for p in ["Astrocytes", "EpCs", "Fibroblasts", "Lymphocytes", "Microglia", "OPCs", "Oligodendrocytes", "PM", "Vascular", "AR1", "AR2"]},
            "f_AR1": "AR1 fraction of astrocytes.", "f_AR2": "AR2 fraction of astrocytes.",
            "S1_grid_stability": "S1: fraction of the threshold grid (5-20% AR1/AR2) giving the modal label.",
            "S4_q_AR1": "S4: BH q of the binomial test for AR1 excess.", "S4_q_AR2": "S4: BH q of the binomial test for AR2 excess.",
            "S5_scores_astro_mean_upr": "Sample-mean astrocyte UPR score (module 1).", "S5_scores_astro_mean_reactive": "Sample-mean astrocyte Reactive score (module 3).",
            "S5b_scores_astro_m22_mean_upr": "Sample-mean astrocyte UPR score (module 1; S5b).", "S5b_scores_astro_m22_mean_reactive": "Sample-mean astrocyte Reactive score (module 22).",
            "S5c_scores_micro_mean_upr": "Sample-mean microglia UPR score (module 9).", "S5c_scores_micro_mean_reactive": "Sample-mean microglia Reactive score (module 5).",
            "S6_z_upr": "S6: averaged astrocyte+microglia UPR z score.", "S6_z_reactive": "S6: averaged astrocyte+microglia Reactive z score.",
            "astro_micro_kappa": "Cohen's kappa of the astrocyte and microglia score calls over all samples.",
            "S8_p_Mixed": "S8: bootstrap probability of Mixed.", "S8_p_Homeostatic": "S8: bootstrap probability of Homeostatic.",
            "S8_p_Reactive": "S8: bootstrap probability of Reactive.", "S8_p_UPR-high": "S8: bootstrap probability of UPR-high.",
            "S8_confidence": "S8: probability of the modal label.",
            "S0_original": "S0 original rule (AR1 > 10% first).", "S1_grid_modal": "S1 modal label over the threshold grid.",
            "S2_order_free": "S2 10% rule, order-free.", "S3a_ctrl90": "S3a control 90th percentile.", "S3b_gmm": "S3b Gaussian mixture.",
            "S4_binomial": "S4 binomial test.", "S5_scores_astro": "S5 astrocyte module scores.", "S5b_scores_astro_m22": "S5b astrocyte scores with module 22.",
            "S5c_scores_micro": "S5c microglia module scores (validation).", "S6_multicellular": "S6 concordant astrocyte+microglia call (validation).",
            "S8_bootstrap": "S8 bootstrap modal label.", "consensus": "Majority of the seven astrocyte-based votes (S2, S3a, S3b, S4, S5, S5b, S8).",
            "agreement": "Fraction of votes equal to the consensus.", "n_votes": "Number of votes.", "final_group": "Final group (agreement >= 2/3; else Borderline; < 30 astrocytes Unclassified).",
            "unclassified_reason": "Why the sample is Unclassified.", "sex": "Sex.", "age": "Age at death.",
            "flag_incidental_lbd_control": "Sensitivity flag: incidental-LBD control.", "flag_dbs_or_pallidotomy": "Sensitivity flag: DBS or pallidotomy.",
            "flag_infection_sepsis": "Sensitivity flag: infection or sepsis.", "flag_age_lt60": "Sensitivity flag: age < 60."},
        "Thresholds": {"threshold": "Scheme and quantity.", "value": "Threshold value.", "definition": "Definition."},
        "PD_enrichment_by_group": {"label": "Scheme or sensitivity subset.", "kind": "scheme or sensitivity analysis.", "group": "Program tested (UPR-high or Reactive vs Homeostatic).",
                                   "OR": "Odds ratio PD vs control.", "lo": "95% CI lower bound.", "hi": "95% CI upper bound.", "p": "Fisher exact p value.",
                                   "n_group_PD": "PD samples in the program group.", "n_group_Ctrl": "Control samples in the program group.",
                                   "n_homeostatic_PD": "PD samples in the Homeostatic group.", "n_homeostatic_Ctrl": "Control samples in the Homeostatic group."}}
    save_table(13, "Donor-group classification of the snRNA-seq samples", "Supplementary_Table_13_Donor_group_classification",
               "Classification of every donor x region snRNA-seq sample into the UPR-high, Reactive or Homeostatic donor group by the original 10% rule and seven alternative astrocyte-based schemes, the consensus used as the final group, and the PD enrichment of each program.",
               "Donor x region samples with >= 30 astrocytes: S0 original rule; S2 order-free 10% rule; S3a control-referenced 90th percentile; S3b Gaussian mixture on log fractions; S4 binomial test against a 5% background; S5/S5b sample-mean module scores thresholded by a BIC-selected Gaussian mixture; S8 bootstrap of nuclei. Final group = consensus of S2, S3a, S3b, S4, S5, S5b and S8 when >= 2/3 agree (Borderline otherwise). S1 (threshold grid), S5c (microglia only) and S6 (astrocyte + microglia) are validation schemes. PD enrichment: Fisher exact test, PD vs control, of each program group vs Homeostatic.",
               "Fig. 4E-G; Extended Data Fig. 7E-G",
               "results/03_classification/donor_group_classification_revision.csv; unit_classification_all_schemes.csv; thresholds_used.csv; pd_enrichment_by_group.csv",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 14
def table14():
    c = csv(R / "08_composition" / "composition_clr_mwu_bh.csv")
    assert len(c) == 56 and {"q_bh_all", "q_bh_within_population_region"} <= set(c.columns)
    s = relabel_columns(csv(R / "08_composition" / "state_proportion_by_donor_group.csv"))
    xf = csv(R / "64_fig2d_3d" / "fractions_per_sample.csv")
    xf = xf[["cell_type", "donor", "region", "condition", "subpopulation", "n_cells", "n_celltype", "fraction", "clr"]]
    xt = csv(R / "64_fig2d_3d" / "summary_tests.csv")
    rf = csv(R / "65_fig2a_3a_region" / "fractions_per_sample.csv")
    rf = rf[["cell_type", "donor", "region", "condition", "subpopulation", "n_nuclei", "n_celltype", "fraction", "clr"]]
    rt = csv(R / "65_fig2a_3a_region" / "summary_tests.csv")
    sheets = {"PD_vs_control_CLR": c, "States_by_donor_group": s, "snRNA_region_fractions": rf, "snRNA_region_tests": rt,
              "Xenium_GM_fractions": xf, "Xenium_GM_tests": xt}
    descr = {"PD_vs_control_CLR": "PD vs control per subpopulation and region (56 tests: astrocytes 12, microglia 8, oligodendrocytes 20, OPCs 10, vascular 6): CLR-transformed proportions within each population, Mann-Whitney U; BH correction within population x region and across all 56 tests.",
             "States_by_donor_group": "Astrocyte and microglia state proportions by snRNA-seq donor group (final group): medians per group, Kruskal-Wallis across the three groups (BH q) and pairwise Mann-Whitney U against the Homeostatic group.",
             "snRNA_region_fractions": "Fig. 2A (right) and 3A (right): fraction of each astrocyte and microglia subpopulation among the nuclei of its cell type in each snRNA-seq sample (donor x region; samples with >= 20 nuclei of the cell type).",
             "snRNA_region_tests": "Fig. 2A and 3A: median and quartiles (the box plots) per region; putamen vs caudate, two-sided Wilcoxon signed-rank test on the CLR values paired by donor (donors with both regions), BH within cell type.",
             "Xenium_GM_fractions": "Fig. 2D and 3D: fraction of each astrocyte and microglia subpopulation among the cells of its cell type in the striatal grey matter domain of each Xenium sample (one section per donor x region; 12 PD and 12 control donors per region).",
             "Xenium_GM_tests": "Fig. 2D and 3D: median and quartiles (the box plots) and mean per condition and region; two-sided Mann-Whitney U on the CLR values, BH within cell type x region."}
    cols = {"PD_vs_control_CLR": {"median_prop_pd": "Median proportion of the subpopulation within its population, PD samples.",
                                  "median_prop_ctrl": "Median proportion, control samples.", "clr_diff": "Difference of the mean CLR value, PD minus control.",
                                  "p_ttest": "Welch t-test p value on the CLR values (check).", "q_bh_all": "BH q across all 56 tests (5 populations x subpopulations x 2 regions).",
                                  "q_bh_within_population_region": "BH q within population x region (as in the original analysis).",
                                  "n_pd": "Number of PD samples.", "n_ctrl": "Number of control samples."},
            "States_by_donor_group": {"median_Homeostatic": "Median proportion in Homeostatic samples.", "median_Reactive": "Median proportion in Reactive samples.",
                                      "median_UPR-high": "Median proportion in UPR-high samples.", "p_kruskal": "Kruskal-Wallis p value across the three groups.",
                                      "p_UPR-high_vs_Homeostatic": "Mann-Whitney U p, UPR-high vs Homeostatic.", "p_Reactive_vs_Homeostatic": "Mann-Whitney U p, Reactive vs Homeostatic.",
                                      "q_kruskal": "BH q of the Kruskal-Wallis tests."},
            "snRNA_region_fractions": {"region": "Putamen or Caudate.", "condition": "PD or Control.", "subpopulation": "snRNA-seq subpopulation.",
                                       "n_nuclei": "Nuclei of the subpopulation in the sample.", "n_celltype": "Nuclei of the cell type in the sample.",
                                       "fraction": "n_nuclei / n_celltype.", "clr": "Centred log-ratio of the counts (pseudocount 0.5) within the cell type."},
            "snRNA_region_tests": {"n_paired_donors": "Donors with both regions (used in the paired test).", "n_Putamen": "Putamen samples (box plot).",
                                   "n_Caudate": "Caudate samples (box plot).", "median_Putamen": "Median fraction, putamen (centre line).",
                                   "q1_Putamen": "25th percentile, putamen (box).", "q3_Putamen": "75th percentile, putamen (box).",
                                   "median_Caudate": "Median fraction, caudate.", "q1_Caudate": "25th percentile, caudate.", "q3_Caudate": "75th percentile, caudate.",
                                   "wilcoxon_p": "Two-sided Wilcoxon signed-rank p value on the CLR values, paired by donor.", "q_bh": "BH q within cell type."},
            "Xenium_GM_fractions": {"region": "C, caudate; P, putamen.", "condition": "PD or Control.", "subpopulation": "Xenium subpopulation.",
                                    "n_cells": "Cells of the subpopulation in the striatal grey matter of the sample.",
                                    "n_celltype": "Cells of the cell type in the striatal grey matter of the sample.",
                                    "fraction": "n_cells / n_celltype.", "clr": "Centred log-ratio of the counts (pseudocount 0.5) within the cell type."},
            "Xenium_GM_tests": {"region": "C, caudate; P, putamen.", "subpopulation": "Xenium subpopulation.", "n_PD": "PD samples.", "n_control": "Control samples.",
                                "median_PD": "Median fraction, PD samples (centre line).", "q1_PD": "25th percentile, PD (box).", "q3_PD": "75th percentile, PD (box).",
                                "median_control": "Median fraction, control samples.", "q1_control": "25th percentile, control.", "q3_control": "75th percentile, control.",
                                "mean_PD": "Mean fraction, PD samples.", "mean_control": "Mean fraction, control samples.",
                                "mwu_p": "Two-sided Mann-Whitney U p value on the CLR values.", "q_bh": "BH q within cell type x region."}}
    save_table(14, "Compositional analysis", "Supplementary_Table_14_Compositional_analysis",
               "Subpopulation abundance in PD vs control per region with the multiple-testing correction both within population x region and across all 56 tests (joint correction), and astrocyte/microglia state proportions by donor group.",
               "Per donor x region sample, counts of each subpopulation within its population, CLR transform (pseudocount 0.5), two-sided Mann-Whitney U per region; BH within population x region and across all 56 tests (column q_bh_all). Donor-group proportions use the final snRNA-seq groups (Extended Data Table 13).",
               "Fig. 2A, 2D, 2F-G, Fig. 3A, 3D, 3F-G, Extended Data Fig. 4D (correction family); Fig. 4F; Response to reviewer 1, comment 8 (error bars); Response to reviewer 2, minor 1 (DAM)",
               "results/08_composition/composition_clr_mwu_bh.csv; state_proportion_by_donor_group.csv; results/64_fig2d_3d/{fractions_per_sample,summary_tests}.csv (script 64, Xenium); results/65_fig2a_3a_region/{fractions_per_sample,summary_tests}.csv (script 65, snRNA-seq by region)", sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 15
def table15():
    d = csv(R / "58_fig5abc" / "de_all_celltypes_combined.csv.gz")
    cmp_lab = {"PD": "PD vs control", "UPR": "UPR-high vs Homeostatic", "Reactive": "Reactive vs Homeostatic"}
    nn = d[(d.lineage == "non-neuronal") & (d.padj < 0.05)].copy()
    nn["comparison"] = nn.comparison.map(cmp_lab)
    nn = nn.rename(columns={"logFC": "log2FC", "padj": "FDR"}).drop(columns="lineage")
    nn = nn.sort_values(["cell_type", "FDR"])[["cell_type", "comparison", "gene", "log2FC", "FDR"]]
    n_tested = d[d.lineage == "non-neuronal"].groupby(["cell_type", "comparison"]).size()
    print("  table 15: non-neuronal genes tested per cell type x comparison:", n_tested.to_dict())
    sheets = {"PD_vs_ctrl_nonneuronal": nn[nn.comparison == "PD vs control"],
              "UPR-high_vs_Hom_nonneuronal": nn[nn.comparison == "UPR-high vs Homeostatic"],
              "Reactive_vs_Hom_nonneuronal": nn[nn.comparison == "Reactive vs Homeostatic"]}
    xl = pd.ExcelFile(NEUR_XLSX)
    for sh, nm in [("PD vs Control", "PD_vs_ctrl_neurons"), ("UPR-high vs H", "UPR-high_vs_Hom_neurons"), ("Reactive vs H", "Reactive_vs_Hom_neurons")]:
        sheets[nm] = pd.read_excel(xl, sh).rename(columns={"population": "cell_type"})
    tn = csv(R / "58_fig5abc" / "deg_counts_by_tier_nonneuronal.csv")
    tu = csv(R / "58_fig5abc" / "deg_counts_by_tier_neurons.csv")
    for t in (tn, tu):
        t["comparison"] = t.comparison.map(cmp_lab)
    sheets["DEG_counts_nonneuronal"] = tn
    sheets["DEG_counts_neurons"] = tu
    me = csv(R / "28_fig4_de" / "deg_counts_mast_re_vs_edger.csv")
    sheets["DEG_counts_MAST_vs_edgeR"] = me
    sheets["Venn_glia"] = csv(R / "58_fig5abc" / "venn_intersections_go.csv")
    sheets["Venn_neurons"] = csv(R / "58_fig5abc" / "venn_intersections_neurons.csv")
    for c, lab in [("PD", "PD"), ("UPR", "UPR-high"), ("Reactive", "Reactive")]:
        sheets[f"UpSet_{lab}"] = csv(R / "58_fig5abc" / f"upset_intersections_{c}.csv")
    stale = R / "28_fig4_de" / "go_bp_program_categories.csv"
    if mtime(stale) < COUNTS_FIX_DATE:
        note("skipped", f"Table 15: results/28_fig4_de/go_bp_program_categories.csv (GO of UPR-only/Reactive-only/shared program genes) dated {mtime(stale):%Y-%m-%d}, before the 2026-10-21/22 astrocyte/oligodendrocyte counts re-run of script 28, which did not rewrite it -> stale, not included. Same for deg_counts_by_tier_mast_re.csv (superseded by results/58_fig5abc counts).")
    deg = "Rows: genes with FDR < 0.05 (the full tables of tested genes are not included because of size: {} genes tested per cell type and comparison)."
    descr = {"PD_vs_ctrl_nonneuronal": "MAST (donor x region random intercept) PD vs control, nine non-neuronal populations, regions combined. " + deg.format("5,700-9,600"),
             "UPR-high_vs_Hom_nonneuronal": "MAST UPR-high vs Homeostatic samples, nine non-neuronal populations, regions combined. " + deg.format("5,700-9,600"),
             "Reactive_vs_Hom_nonneuronal": "MAST Reactive vs Homeostatic samples, nine non-neuronal populations, regions combined. " + deg.format("5,700-9,600"),
             "PD_vs_ctrl_neurons": "MAST PD vs control in nine neuronal types (separate neuronal analysis), per region and Stouffer-combined; DEG rows only (FDR < 0.05 and |log2FC| > 0.25 in caudate or putamen) as provided.",
             "UPR-high_vs_Hom_neurons": "MAST UPR-high vs Homeostatic samples in the neuronal types; DEG rows only.",
             "Reactive_vs_Hom_neurons": "MAST Reactive vs Homeostatic samples in the neuronal types; DEG rows only.",
             "DEG_counts_nonneuronal": "Number of DEGs (FDR < 0.05) per non-neuronal population, comparison and |log2FC| tier, up and down (Fig. 5A, non-neuronal).",
             "DEG_counts_neurons": "Number of DEGs per neuronal type, comparison and |log2FC| tier (Fig. 5A, neurons).",
             "DEG_counts_MAST_vs_edgeR": "DEGs (FDR < 0.05, |log2FC| >= 0.25) of the four glial populations with MAST (primary) and edgeR pseudobulk (check).",
             "Venn_glia": "Venn categories per glial population (strict universe |log2FC| >= 1 in any comparison; membership |log2FC| >= 0.5 in the comparison; FDR < 0.05): size and genes (Fig. 5B).",
             "Venn_neurons": "The same Venn categories for MSN-M, MSN-S and four interneuron types (Extended Data Fig. 11A).",
             "UpSet_PD": "UpSet intersections across all 18 cell types, PD vs control (strict universe |log2FC| >= 1, membership |log2FC| >= 0.25; intersections >= 3 genes) (Fig. 5C).",
             "UpSet_UPR-high": "UpSet intersections, UPR-high comparison (intersections >= 10 genes) (Fig. 5C).",
             "UpSet_Reactive": "UpSet intersections, Reactive comparison (intersections >= 10 genes) (Fig. 5C)."}
    nc = {"direction": "up or down in the first group.", "deg_region": "Region(s) where the gene passes the DEG threshold.",
          "log2FC_Caudate": "log2 fold change, caudate.", "fdr_Caudate": "MAST FDR, caudate.", "log2FC_Putamen": "log2 fold change, putamen.",
          "fdr_Putamen": "MAST FDR, putamen.", "stouffer_z": "Stouffer-combined z of the two regions.", "stouffer_q": "BH q of the Stouffer z."}
    dc = {"comparison": "Comparison (reference = Homeostatic samples for the donor-group contrasts).", "log2FC": "log2 fold change (first group vs reference) of the region with the smaller p value.",
          "FDR": "MAST hurdle LRT, BH over genes within cell type x region x comparison; a gene is significant if FDR < 0.05 in either region (value shown: region with the smaller p)."}
    tc = {"tier": "|log2FC| tier.", "up": "Number of up-regulated DEGs.", "down": "Number of down-regulated DEGs."}
    cols = {k: dc for k in ["PD_vs_ctrl_nonneuronal", "UPR-high_vs_Hom_nonneuronal", "Reactive_vs_Hom_nonneuronal"]}
    cols.update({k: nc for k in ["PD_vs_ctrl_neurons", "UPR-high_vs_Hom_neurons", "Reactive_vs_Hom_neurons"]})
    cols.update({"DEG_counts_nonneuronal": tc, "DEG_counts_neurons": tc,
                 "DEG_counts_MAST_vs_edgeR": {"MAST_RE": "DEGs with MAST (donor x region random effect).", "edgeR": "DEGs with edgeR pseudobulk.",
                                              "comparison": "Comparison (UPR_vs_Other / Reactive_vs_Other = UPR-high / Reactive vs Homeostatic samples)."},
                 "Venn_glia": {"category": "Venn category.", "gene_count": "Number of genes.", "genes": "Genes."},
                 "Venn_neurons": {"category": "Venn category.", "gene_count": "Number of genes.", "genes": "Genes."},
                 "UpSet_PD": {"cell_types": "Cell types sharing the genes.", "n_genes": "Number of genes in the intersection."},
                 })
    cols["UpSet_UPR-high"] = cols["UpSet_Reactive"] = cols["UpSet_PD"]
    save_table(15, "Differential expression: PD vs control and donor programs", "Supplementary_Table_15_Differential_expression",
               "Donor-level differential expression for PD vs control, UPR-high vs Homeostatic and Reactive vs Homeostatic samples in all glial and non-neuronal populations and in nine neuronal types; DEG counts by fold-change tier and Venn and UpSet intersections (GO enrichment of the Venn categories: Extended Data Table 21).",
               "Non-neuronal populations: MAST hurdle model per population x region, ~ group + cellular detection rate + age + sex + PMI + brain bank + (1 | donor x region sample), log2 CPM, <= 500 nuclei per sample, genes detected in >= 10% of nuclei, hurdle LRT, BH within each fit. Reference for the program contrasts = Homeostatic samples (Borderline, Unclassified and the other program left out). Regions combined: a gene is significant if FDR < 0.05 in either region; log2FC and FDR are taken from the region with the smaller p. DEG = FDR < 0.05 and |log2FC| >= 0.25 (tiers 0.25-0.5, 0.5-1, 1-2, >= 2). Venn: strict universe |log2FC| >= 1 in any comparison, membership |log2FC| >= 0.5; UpSet: membership |log2FC| >= 0.25. Pseudogene-like IDs (AC/AL/LINC/AP/AF...) are excluded from Venn/UpSet/GO but kept in the DE sheets. Neurons: MAST hurdle per neuronal type and region with the same covariates and a donor x region random intercept (tables of DEGs only: FDR < 0.05 and |log2FC| > 0.25 in caudate or putamen). GO: Enrichr GO_Biological_Process_2023, ribosomal/mitochondrial transcripts removed from the input.",
               "Fig. 5A-C; Extended Data Fig. 9A-B, 11A; Response to reviewer 1, comment 9",
               "results/58_fig5abc/de_all_celltypes_combined.csv.gz, deg_counts_by_tier_*.csv, venn_intersections_*.csv, upset_intersections_*.csv; results/28_fig4_de/deg_counts_mast_re_vs_edger.csv; inputs/neuronal_mast/MAST_DEGs_neuronal_types.xlsx",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 16
def table16():
    D = R / "36_mofacell"
    ve = csv(D / "variance_explained.csv").rename(columns={"Unnamed: 0": "view"})
    fs = csv(D / "factor_scores.csv", dtype={"Subject": str})
    cls = csv(R / "03_classification" / "donor_group_classification_revision.csv").set_index(["donor", "region"])
    fs.insert(0, "sample", fs.unit.map(anon_unit))
    fs.insert(1, "donor", fs.Subject.map(anon))
    fs["snRNA_group"] = [cls.snRNA_group.get((d_, r_)) for d_, r_ in zip(fs.donor, fs.Region)]
    fs = fs.drop(columns=["unit", "Subject"])
    fa = csv(D / "factor_associations.csv")
    fa["test"] = fa.test.map(relabel_text_assoc)
    ld = csv(D / "loadings.csv.gz")
    ld["abs_weight"] = ld.weight.abs()
    top = (ld[ld.abs_weight > 0].sort_values("abs_weight", ascending=False).groupby(["view", "factor"]).head(50)
           .sort_values(["factor", "view", "abs_weight"], ascending=[True, True, False]))
    top["rank"] = top.groupby(["view", "factor"]).cumcount() + 1
    top = top[["factor", "view", "rank", "gene", "weight"]]
    gc = csv(D / "factor_gene_correlations.csv.gz")
    gc = gc[gc.factor.isin(["Factor2", "Factor3"])]
    gtop = gc.sort_values("rho", ascending=False).groupby(["view", "factor"]).head(100).copy()
    gtop["program"] = gtop.factor.map({"Factor2": "Reactive", "Factor3": "UPR-high"})
    gtop["rank"] = gtop.groupby(["view", "factor"]).cumcount() + 1
    gtop = gtop.sort_values(["factor", "view", "rank"])[["program", "factor", "view", "rank", "gene", "rho"]]
    gs = csv(D / "factor_gsea.csv")
    gs["program"] = gs.program.replace({"UPR": "UPR-high"})
    sh = csv(D / "factor_sharing.csv")
    gsh = csv(D / "factor_gsea_sharing.csv")
    gsh["program"] = gsh.program.replace({"UPR": "UPR-high"})
    sheets = {"Variance_explained": ve, "Factor_scores": fs, "Factor_associations": fa, "Top_loadings": top,
              "Top_gene_factor_correlations": gtop, "Factor_GSEA_Hallmark": gs, "Factor_gene_sharing": sh, "Factor_pathway_sharing": gsh}
    descr = {"Variance_explained": "Variance explained (R2, %) per view (cell population) and factor.",
             "Factor_scores": "Factor scores of every donor x region sample with its snRNA-seq donor group.",
             "Factor_associations": "Association of each factor with the donor programs (AUC for PD vs control, UPR-high vs other and Reactive vs other samples; Spearman with program scores and state fractions) and with covariates (brain bank, sex, region, age, PMI, astrocyte nuclei); BH within each family.",
             "Top_loadings": "Top 50 genes per factor and view by absolute MOFA weight (non-zero weights; variable genes used by the model).",
             "Top_gene_factor_correlations": "Top 100 genes per view most positively correlated (Spearman, log-CPM over samples) with the Reactive (Factor 2) and UPR (Factor 3) factor scores - the gene sets compared between views for gene sharing.",
             "Factor_GSEA_Hallmark": "Pre-ranked GSEA (MSigDB Hallmark 2020, 1,000 permutations) of the gene-factor correlations per view, Reactive and UPR factors.",
             "Factor_gene_sharing": "Gene-level sharing for every factor and pair of views: Spearman correlation of the gene-factor correlations, top-100 overlap (observed, expected, hypergeometric p, shared genes) and correlation of the MOFA weights over shared variable genes.",
             "Factor_pathway_sharing": "Pathway-level sharing: Spearman correlation of the Hallmark NES between pairs of views (Reactive and UPR factors)."}
    fac = {f"Factor{i}": f"Score (or R2) of factor {i}." for i in range(1, 11)}
    cols = {"Variance_explained": {**fac},
            "Factor_scores": {**fac, "snRNA_group": "snRNA-seq donor group of the sample (final group)."},
            "Factor_associations": {"test": "Association tested.", "family": "Test family (design, program, covariate) for the BH correction.",
                                    "stat": "Statistic: AUC (two groups) or Spearman rho.", "kind": "Type of statistic.", "q": "BH q within the family."},
            "Top_loadings": {"rank": "Rank by |weight| within factor and view.", "weight": "MOFA weight (loading)."},
            "Top_gene_factor_correlations": {"rank": "Rank within view and factor.", "rho": "Spearman correlation of the gene (log-CPM) with the factor score."},
            "Factor_GSEA_Hallmark": {"term": "Hallmark gene set.", "NES": "Normalised enrichment score (sign follows the factor orientation).", "fdr": "GSEA FDR q.",
                                     "leading_edge": "Leading-edge genes."},
            "Factor_gene_sharing": {"view1": "First view.", "view2": "Second view.", "n_genes": "Genes expressed in both views.",
                                    "rho_gene_cor": "Spearman correlation of the gene-factor correlations of the two views.",
                                    "top_shared": "Genes shared by the top 100 of both views.", "top_expected": "Expected overlap.",
                                    "p_top": "Hypergeometric p of the overlap.", "shared_genes": "Shared genes.",
                                    "n_shared_hvg": "Variable genes shared by the two views.", "rho_weights": "Spearman correlation of the MOFA weights over the shared variable genes."},
            "Factor_pathway_sharing": {"view1": "First view.", "view2": "Second view.", "n_sets": "Gene sets tested in both views.", "rho_nes": "Spearman correlation of the NES."}}
    save_table(16, "Multicellular factor analysis (MOFAcell)", "Supplementary_Table_16_Multicellular_factor_analysis",
               "Multicellular programs from a multi-view factor model of seven cell populations: variance explained, factor scores, association of the factors with the donor programs and covariates, top genes per factor and view, and gene- and pathway-level sharing between cell types. Factor 3 captures the UPR program (UPR-high vs other samples AUC 0.98) and Factor 2 the Reactive program (AUC 0.94).",
               "Pseudobulk (sum of raw counts) per population x donor x region sample with >= 10 nuclei; views with >= 40 samples (astrocytes, microglia, oligodendrocytes, OPCs, vascular, PM, fibroblasts); filter_by_expr, sex-chromosome genes removed, log1p CPM, 3,000 variable genes per view, cross-population marker genes removed (liana filter_view_markers); MOFA2 via muon, 10 factors. Associations: Mann-Whitney AUC and Spearman, BH within family. Gene sharing: Spearman gene-factor correlations over all expressed genes, top-100 overlap. GSEA: gseapy prerank, Hallmark 2020, 1,000 permutations, seed 0.",
               "Extended Data Fig. 11C; Response to reviewer 1, comment 15",
               "results/36_mofacell/variance_explained.csv, factor_scores.csv, factor_associations.csv, loadings.csv.gz, factor_gene_correlations.csv.gz, factor_gsea.csv, factor_sharing.csv, factor_gsea_sharing.csv",
               sheets, descr, cols)


def relabel_text_assoc(s):
    return s.replace("UPR vs other samples", "UPR-high vs other samples") if isinstance(s, str) else s


# ----------------------------------------------------------------------------------------------- Table 17
def table17():
    sheets, descr = {}, {}
    for lin in ["Astrocytes", "Microglia", "Oligodendroglia"]:
        f = SCENIC / lin / "consensus_regulons.csv"
        x = csv(f)
        nm = f"Regulons_{lin}"
        sheets[nm] = x
        descr[nm] = f"{lin}: consensus regulons (TF, target gene, number of GRN seeds in which the TF-target link was recovered, mean GRNBoost2 importance weight); {x.TF.nunique()} regulons, {len(x)} TF-target pairs."
    ta = csv(R / "61_regulons" / "tests_all.csv")
    ta["category"] = ta.category.replace({"UPR": "UPR-high"})
    rs = csv(R / "61_regulons" / "response_shared.csv")
    rs["category"] = rs.category.replace({"UPR": "UPR-high"})
    ss = csv(R / "61_regulons" / "subpop_specific.csv")
    ma = csv(R / "61_regulons" / "mean_auc_by_subpop.csv").rename(columns={"Unnamed: 0": "subpopulation"})
    ma = ma.drop(columns=["lineage"]).melt(id_vars="subpopulation", var_name="regulon", value_name="mean_AUC").dropna()
    ma = ma.pivot_table(index="regulon", columns="subpopulation", values="mean_AUC").reset_index()
    sheets.update({"Tests_all": ta, "Response_shared": rs, "Subpopulation_specific": ss, "Mean_AUC_by_subpopulation": ma})
    descr.update({"Tests_all": "Every regulon x comparison: nuclei-level Wilcoxon test with Cohen's d and donor x region sample-level signed-rank test, BH within comparison; strategy 'response' (state vs its homeostatic counterpart) or 'specific' (state vs all other states of the lineage).",
                  "Response_shared": "Regulons up (d >= 0.3, both tests significant) in each response category (UPR-high, Reactive, control-like) and in how many of its subpopulations.",
                  "Subpopulation_specific": "Subpopulation-specific regulons (state vs all other states of the lineage) that pass the thresholds.",
                  "Mean_AUC_by_subpopulation": "Mean AUCell score of every regulon per subpopulation (blank = regulon not inferred in that lineage)."})
    tcols = {"n_x": "Nuclei of the tested state.", "n_y": "Nuclei of the reference.", "mean_x": "Mean AUC, tested state.", "mean_y": "Mean AUC, reference.",
             "d": "Cohen's d (tested state minus reference).", "p_cells": "Wilcoxon p (nuclei).", "n_samples": "Donor x region samples with both groups (>= 10 nuclei each).",
             "frac_samples_up": "Fraction of samples in which the state has the higher mean AUC.", "p_samples": "Wilcoxon signed-rank p over samples.",
             "fdr_cells": "BH q (nuclei).", "fdr_samples": "BH q (samples).", "up": "Up in the state (d >= 0.3, fdr_cells < 0.05 and fdr_samples < 0.05).",
             "strategy": "'response' = vs homeostatic counterpart; 'specific' = vs all other states.", "category": "Response category or lineage.",
             "comparison": "Comparison label.", "x": "Tested state.", "y": "Reference."}
    cols = {f"Regulons_{l}": {"target": "Target gene.", "n_runs": "Number of the 3 GRN seeds recovering the link (>= 2 kept).", "weight": "Mean GRNBoost2 importance."} for l in ["Astrocytes", "Microglia", "Oligodendroglia"]}
    cols.update({"Tests_all": tcols, "Subpopulation_specific": tcols,
                 "Response_shared": {"category": "Response category.", "n_up": "Number of comparisons of the category in which the regulon is up.",
                                     "n_comparisons": "Comparisons in the category.", "up_in": "States in which the regulon is up.", "shared": "Up in all comparisons of the category.",
                                     "shared_all_but_one": "Up in all but one comparison.", "mean_d": "Mean Cohen's d over the comparisons."},
                 "Mean_AUC_by_subpopulation": {c: f"Mean AUCell score in {c}." for c in ma.columns if c != "regulon"}})
    save_table(17, "Transcription-factor regulons (SCENIC)", "Supplementary_Table_17_Regulons",
               "Regulons inferred with SCENIC in astrocytes, microglia and the oligodendrocyte lineage, their activity per subpopulation and the regulons shared by the states of each response program or specific to one state.",
               "pySCENIC 0.12.1 ( cisTarget hg38 v10 clustered rankings and motifs v10nr_clust): GRNBoost2 on raw counts of <= 1,500 nuclei per subpopulation (sample-balanced), 3 seeds; regulons kept if recovered in >= 2 seeds with >= 10 targets (astrocytes 138, microglia 170, oligodendroglia 103); AUCell on all nuclei. Tests: nuclei-level Wilcoxon (Cohen's d >= 0.3) and donor x region sample-level signed-rank test, BH. Response-shared and subpopulation-specific strategies as in Methods. Caveat: immediate-early regulons (FOS, JUN, EGR1, ATF3) may also respond to post-mortem or nuclei-isolation stress.",
               "Results (AR2 and M1 regulatory programs)",
               "scenic_revision/{Astrocytes,Microglia,Oligodendroglia}/consensus_regulons.csv; results/61_regulons/tests_all.csv, response_shared.csv, subpop_specific.csv, mean_auc_by_subpop.csv",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 18
def concat16(suffix):
    out = []
    for f in sorted((R / "16_module_consistency").glob(f"*__{suffix}.csv")):
        x = csv(f)
        if "dataset" not in x.columns:
            x.insert(0, "dataset", f.name.split("__")[0])
        out.append(x)
    return pd.concat(out, ignore_index=True)


def table18():
    sheets, descr = {}, {}
    sheets["Module_coverage"] = concat16("coverage")
    sheets["Module_coherence"] = concat16("coherence")
    sheets["Module_PD_association"] = concat16("pd_association")
    sheets["Module_PD_by_region"] = concat16("fullard_per_region")
    rn = concat16("random_nulls_summary")
    sheets["Random_gene_set_nulls"] = rn
    sheets["Coupling_without_shared_genes"] = csv(R / "16_module_consistency" / "coupling_unique_genes_all.csv")
    sheets["Reproducibility_scorecard"] = csv(R / "17_reproducibility" / "scorecard_long.csv")
    descr.update({"Module_coverage": "Coverage of the program modules in each dataset (genes present and expressed).",
                  "Module_coherence": "Module coherence: mean gene-gene Spearman correlation over metacells vs 100 expression-matched random gene sets (empirical p, z vs null, fraction of genes with positive item-rest correlation).",
                  "Module_PD_association": "PD vs control of the donor x region pseudobulk module z scores: mean difference, Mann-Whitney p, fraction of PD samples above the control 90th percentile and binomial upper-tail p.",
                  "Module_PD_by_region": "The same per region (this study: caudate, putamen; Fullard et al. 2024: five regions; Menon et al. 2026: four regions).",
                  "Random_gene_set_nulls": "Observed statistics (astrocyte-microglia coupling P2, UPR-Reactive separation P3, cross-region consistency P6) vs 100 expression-matched random gene-set pairs.",
                  "Coupling_without_shared_genes": "Astrocyte-microglia coupling of the program scores with and without the genes shared by the astrocyte and microglia modules, vs the random null.",
                  "Reproducibility_scorecard": "Property-by-property reproducibility of each program in each dataset (P1 coherence, P2 coupling, P3 separation, P4 PD upper tail, P5 PD mean shift, P6 cross-region consistency): value, p, n."})
    # label transfer (scripts 14, 31): the astrocyte classifier was trained on layers['counts'], corrupt for astrocytes
    astro_stale = mtime(R / "14_fullard_projection" / "Astrocytes_fullard_transfer_pd_vs_ctrl.csv") < COUNTS_FIX_DATE
    lt = []
    for ct in ["Astrocytes", "Microglia"]:
        for name, d_ in [("Fullard 2024", "14_fullard_projection"), ("Menon 2026", "31_menon2026_label_transfer")]:
            f = R / d_ / f"{ct}_fullard_transfer_pd_vs_ctrl.csv"
            if ct == "Astrocytes" and mtime(f) < COUNTS_FIX_DATE:
                continue
            x = csv(f)
            x.insert(0, "celltype", ct)
            x.insert(0, "dataset", name)
            lt.append(x)
    sheets["Label_transfer_PD_vs_ctrl"] = pd.concat(lt, ignore_index=True)
    adj = csv(R / "31_menon2026_label_transfer" / "pd_vs_ctrl_adjusted.csv")
    if astro_stale:
        adj = adj[adj.celltype != "Astrocytes"]
    sheets["Label_transfer_Menon_adjusted"] = adj
    descr["Label_transfer_PD_vs_ctrl"] = ("Projection-free test: logistic classifier trained on our annotated subpopulations, applied to the nuclei of Fullard et al. 2024 (multiregion) and Menon et al. 2026 (putamen, substantia nigra); donor x region subtype fractions PD vs control (Mann-Whitney per sample and per donor, BH over subtypes)."
                                          + (" Microglia only: the astrocyte classifier was trained on the corrupt astrocyte counts layer and must be re-run (see README)." if astro_stale else ""))
    descr["Label_transfer_Menon_adjusted"] = "Menon et al. 2026: transferred-state fractions PD vs control, unadjusted and adjusted for age, sex, PMI and sequencing depth (OLS), and upper-tail fraction." + (" Microglia only (astrocytes pending re-run)." if astro_stale else "")
    wpc = R / "31_menon2026_label_transfer" / "within_pd_copathology.csv"
    if astro_stale:
        note("skipped", "Table 18: results/31_menon2026_label_transfer/within_pd_copathology.csv (the table behind 'AR1 vs Thal rho = -0.37, p = 0.023, n = 37, 56 tests q >= 0.14', cited as Supplementary Table X) NOT included: its astrocyte rows come from the label-transfer classifier of scripts 14/31, trained on layers['counts'] of the glia h5ad, which matches the nucleus for only 3.4% of astrocytes (CHANGELOG 2026-10-21, step 38); held-out accuracy of the astrocyte classifier 0.32-0.52 vs 0.71-0.76 for microglia. The BH family (56 tests) mixes these rows with microglia rows. Re-run scripts 14 and 31 with common.glia_counts, then re-run this script (it includes the sheet automatically once the files are newer than 2026-10-21).")
        note("skipped", "Table 18: astrocyte rows of the Fullard and Menon label-transfer PD vs control tables (14_fullard_projection/Astrocytes_*, 31_menon2026_label_transfer/Astrocytes_*, astrocyte rows of pd_vs_ctrl_adjusted.csv) left out for the same reason; microglia rows included. Downstream uses of the astrocyte transfer fractions (results/32_sex_upr/sex_label_transfer.csv, script 40 Fullard AR1 vs AR2) are affected as well.")
    else:
        sheets["Menon_states_vs_copathology"] = csv(wpc)
        descr["Menon_states_vs_copathology"] = "Menon et al. 2026, PD donors: transferred-state fractions vs co-pathology (plaque total, Thal phase, NFT Braak, AD diagnosis), Spearman, BH over all 56 tests."
    for k, f, dsc in [("Menon_scores_PD_vs_ctrl", "test_A.csv", "Menon et al. 2026: UPR and Reactive scores PD vs control per region and cell type (difference, Mann-Whitney p, upper-tail fraction, adjusted beta and p)."),
                      ("Menon_scores_vs_copathology", "test_B.csv", "Menon et al. 2026, PD donors: program scores vs co-pathology variables (Spearman, BH over all tests)."),
                      ("Menon_scores_amyloid_adjusted", "test_C.csv", "Menon et al. 2026: PD effect on the program scores in amyloid-free donors only and adjusted for plaque load."),
                      ("Menon_scores_AD_diagnosis", "test_D.csv", "Menon et al. 2026: program scores of PD donors without and with neuropathological AD vs controls.")]:
        sheets[k] = csv(R / "30_menon2026" / f)
        descr[k] = dsc
    sheets["External_copathology_rho"] = csv(R / "29_copathology" / "copathology_spearman.csv")
    sheets["External_copathology_groups"] = csv(R / "29_copathology" / "group_tests.csv")
    descr["External_copathology_rho"] = "Other public cohorts (Wang et al. 2024 and others with stage information): program scores vs co-pathology stage (Spearman)."
    descr["External_copathology_groups"] = "Other public cohorts: program scores of disease groups (AD, PD, PD dementia, LBD) vs controls or PD (Mann-Whitney, upper-tail fraction)."
    # annotation benchmark (script 29) and BICAN (script 59)
    A = R / "29_annotation_benchmark"
    sil = csv(A / "silhouette_per_nucleus.csv.gz")
    sils = sil.groupby(["population", "subpopulation"]).silhouette.agg(["size", "mean", "median"]).reset_index().rename(columns={"size": "n_nuclei"})
    sheets.update({"Annot_stability_bootstrap": csv(A / "stability_bootstrap.csv"), "Annot_silhouette_states": sils,
                   "Annot_silhouette_classes": csv(A / "silhouette_major_classes.csv"), "Annot_donor_presence": csv(A / "donor_presence.csv"),
                   "Annot_ref_signatures": csv(A / "ref_signature_correspondence.csv"), "Annot_ref_label_transfer": csv(A / "ref_label_transfer.csv")})
    descr.update({"Annot_stability_bootstrap": "Leiden stability: 20 subsamples of 80% of the nuclei, re-clustered; adjusted Rand index and best-match Jaccard index per annotated state.",
                  "Annot_silhouette_states": "Silhouette width of every astrocyte and microglia state in the stored PCA embedding (summary of the per-nucleus values: n, mean, median).",
                  "Annot_silhouette_classes": "Silhouette width of the major cell classes in the same embedding.",
                  "Annot_donor_presence": "Number and fraction of donors (all, PD, control) in which each state is present.",
                  "Annot_ref_signatures": "Two-way signature correspondence with reference atlases (Martirosyan et al. PD substantia nigra; Siletti et al. striatum): z-scored mean score of each reference signature in our states and of our signatures in the reference clusters.",
                  "Annot_ref_label_transfer": "Label transfer of our states onto the reference labels: fraction of each state assigned to each reference cluster."})
    B = R / "59_bican_astro"
    sub = csv(B / "bican_cluster_subgroups.csv").rename(columns={"Unnamed: 0": "cluster"})
    sub.insert(1, "subgroup_map_status", "reconstructed proxy (cluster -> subgroup map not distributed by BICAN)")
    sheets.update({"BICAN_signatures": csv(B / "bican_signature_correspondence.csv"), "BICAN_label_transfer": csv(B / "bican_label_transfer.csv"),
                   "BICAN_cluster_subgroups": sub})
    descr.update({"BICAN_signatures": "BICAN basal ganglia astrocytes (Fu et al. 2026): two-way signature correspondence at subgroup, cluster and dorsal-striatum cluster level.",
                  "BICAN_label_transfer": "Label transfer of our astrocyte states onto the BICAN subgroups and clusters (fraction of each state).",
                  "BICAN_cluster_subgroups": "RECONSTRUCTED cluster -> subgroup map (proxy): BICAN does not distribute the map, so subgroups (STR-GM, STR-WM, extra-STR-GM, ImAstro) were assigned from region of dissection, LHX2 and fibrous vs protoplasmic markers."})
    cols = {"Module_coverage": {"n_module": "Genes in the module.", "n_present": "Module genes present in the dataset.", "n_expressed": "Module genes expressed.", "frac_expressed": "Fraction expressed."},
            "Module_coherence": {"n_genes": "Genes used.", "mean_rho": "Mean pairwise Spearman correlation over metacells.", "null_mean": "Mean of the random-set null.",
                                 "null_q95": "95th percentile of the null.", "p_emp": "Empirical p.", "z_vs_null": "z score vs the null.",
                                 "frac_item_rest_pos": "Fraction of genes with positive item-rest correlation.", "n_metacells": "Number of metacells."},
            "Module_PD_association": {"p_upper_tail_binom": "Binomial p of the PD upper-tail fraction (expected 0.10)."},
            "Random_gene_set_nulls": {"stat": "Statistic.", "real": "Observed value.", "null_mean": "Mean of 100 random gene-set pairs.", "null_q05": "5th percentile of the null.",
                                      "null_q95": "95th percentile.", "p_greater": "Empirical p (observed > null).", "p_less": "Empirical p (observed < null)."},
            "Coupling_without_shared_genes": {"genes": "All module genes or shared genes removed.", "n_shared_removed": "Shared genes removed.", "n_astro": "Astrocyte module genes.",
                                              "n_micro": "Microglia module genes.", "rho": "Spearman astrocyte vs microglia score.", "p_raw": "p of rho.",
                                              "null_mean": "Mean rho of random sets.", "p_vs_null": "Empirical p vs random sets."},
            "Reproducibility_scorecard": {"property": "Reproducibility property.", "value": "Value of the property."},
            "Label_transfer_PD_vs_ctrl": {"subtype": "Transferred state.", "median_ctrl": "Median fraction, controls.", "p_MWU_unit": "Mann-Whitney p over donor x region samples.",
                                          "p_MWU_donor": "Mann-Whitney p over donors (fractions averaged per donor).", "q_donor": "BH q of p_MWU_donor within dataset and cell type."},
            "Label_transfer_Menon_adjusted": {"subtype": "Transferred state.", "mean_pd": "Mean fraction, PD.", "mean_ctrl": "Mean fraction, controls.",
                                              "beta_adj": "Adjusted OLS coefficient of PD.", "p_adj": "p of beta_adj."},
            "Menon_states_vs_copathology": {"subtype": "Transferred state."},
            "Menon_scores_PD_vs_ctrl": {"diff": "Mean difference PD minus control.", "beta_adj": "Adjusted OLS coefficient of PD (age, sex, PMI, counts).", "p_adj": "p of beta_adj."},
            "Menon_scores_amyloid_adjusted": {"analysis": "Analysis.", "diff": "Mean difference PD minus control.", "plaque_beta": "Coefficient of plaque total.", "plaque_p": "p of plaque_beta."},
            "Menon_scores_AD_diagnosis": {"group": "PD group.", "diff": "Mean difference vs controls.", "frac_above_ctrl_p90": "Fraction above the control 90th percentile."},
            "External_copathology_groups": {"group": "Disease group.", "n_group": "Donors in the group.", "reference": "Reference group.", "n_ref": "Donors in the reference.",
                                            "mean_group": "Mean score, group.", "mean_ref": "Mean score, reference.", "diff": "Difference.",
                                            "frac_group_above_ref_p90": "Fraction of the group above the reference 90th percentile."},
            "Annot_stability_bootstrap": {"boot": "Subsample.", "resolution": "Leiden resolution.", "n_clusters": "Clusters found.", "ari": "Adjusted Rand index vs the annotation.",
                                          **{f"jaccard_{s}": f"Best-match Jaccard index of {s}." for s in ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs", "DAM", "M1", "MH", "MH_HSP"]}},
            "Annot_silhouette_states": {"n_nuclei": "Nuclei.", "mean": "Mean silhouette.", "median": "Median silhouette."},
            "Annot_silhouette_classes": {"mean": "Mean silhouette.", "median": "Median silhouette.", "size": "Nuclei sampled."},
            "Annot_donor_presence": {"n_nuclei": "Nuclei.", "frac_donors": "Fraction of donors with the state.", "frac_PD": "Fraction of PD donors.", "frac_Control": "Fraction of control donors."},
            "Annot_ref_signatures": {"reference": "Reference atlas.", "direction": "Which signatures are scored in which dataset.", "signature": "Signature.", "group": "Group scored.", "z": "z-scored mean signature score."},
            "Annot_ref_label_transfer": {"reference": "Reference atlas.", "ref_label": "Reference cluster.", "fraction": "Fraction of the state assigned to the reference cluster."},
            "BICAN_signatures": {"level": "Reference level (subgroup, cluster, dorsal-striatum cluster).", "direction": "Which signatures are scored in which dataset.", "signature": "Signature.", "group": "Group scored.", "z": "z-scored mean score."},
            "BICAN_label_transfer": {"level": "Reference level.", "ref_label": "BICAN subgroup or cluster.", "fraction": "Fraction of the state assigned."},
            "BICAN_cluster_subgroups": {"cluster": "BICAN cluster.", "subgroup_map_status": "Status of the subgroup assignment.", "group": "BICAN subclass group.", "n": "Nuclei.",
                                        "frac_striatal": "Fraction of nuclei dissected from the striatum.", "top_region": "Most frequent region of dissection.",
                                        "wm_z": "Fibrous (white-matter) marker z score.", "gm_z": "Protoplasmic marker z score.", "lhx2_z": "LHX2 z score.",
                                        "subgroup": "Reconstructed subgroup.", **{g: f"Mean {g} expression." for g in ["LHX2", "GFAP", "CD44", "CRYAB", "AQP4", "ID3", "SLC1A2", "GJA1", "SLC6A11", "GRM3", "SPARCL1"]}}}
    save_table(18, "External validation and annotation benchmarking", "Supplementary_Table_18_External_validation_benchmarking",
               "Reproducibility of the UPR and Reactive programs in public PD single-nucleus datasets (module coverage, coherence, PD association, coupling, random gene-set nulls, scorecard), projection-free label transfer of our states to Fullard et al. 2024 and Menon et al. 2026, program scores vs co-pathology in Menon et al. 2026 and other cohorts, and benchmarking of the astrocyte/microglia annotation (stability, silhouettes, donor presence, reference atlases, BICAN basal ganglia astrocytes).",
               "Module consistency: the Hotspot modules of the striatum (astrocyte UPR m1, Reactive m3 / m22; microglia UPR m9, Reactive m5) scored in each dataset (donor x region pseudobulk z scores; metacell coherence; 100 expression-matched random gene sets), summarised in a reproducibility scorecard. Label transfer: logistic-regression classifier trained on the striatal subpopulations, donor-level tests. Menon et al. 2026: program scores vs PD and co-pathology; co-pathology also in the other cohorts. Annotation benchmarking: Leiden stability, silhouettes, reference and BICAN signature correspondence and label transfer. Datasets: this study, Fullard et al. 2024, Kamath et al. 2022, Martirosyan et al. 2024, Menon et al. 2026, Smajic et al. 2022, Wang et al. 2024, Xu et al. 2023, Zhu et al. 2024.",
               "Fig. 6 (external cohorts); Extended Data Fig. 10; Response to reviewer 1, comments 11 and 12; Response to reviewer 2, comment 4",
               "results/16_module_consistency/*__{coverage,coherence,pd_association,fullard_per_region,random_nulls_summary}.csv, coupling_unique_genes_all.csv; results/17_reproducibility/scorecard_long.csv; results/14_fullard_projection/*_pd_vs_ctrl.csv; results/31_menon2026_label_transfer/*pd_vs_ctrl*.csv; results/30_menon2026/test_{A,B,C,D}.csv; results/29_copathology/*.csv; results/29_annotation_benchmark/*.csv; results/59_bican_astro/bican_{signature_correspondence,label_transfer,cluster_subgroups}.csv",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 19
def table19():
    p = pd.read_excel(PANEL, header=None)
    p = p.iloc[1:, 1:3]
    p.columns = ["gene", "selection_rationale"]
    p = p[p.gene.notna()].copy()
    n_annot = p.selection_rationale.notna().sum()
    assert len(p) == 366 and not p.gene.duplicated().any(), (len(p), p.gene.duplicated().sum())
    p["selection_class"] = np.where(p.selection_rationale.notna(), "custom gene (annotated in the panel design file)", "no annotation in the panel design file")
    p["selection_rationale"] = p.selection_rationale.fillna("")
    p = p.sort_values("gene").reset_index(drop=True)
    print(f"  table 19: {len(p)} genes, {n_annot} with a selection annotation")
    if n_annot != 100:
        note("needs decision", f"Table 19: {n_annot} of 366 panel genes carry a selection annotation (expected 100 custom genes); the unannotated genes are presumably the predesigned 10x human brain base panel - confirm.")
    note("needs decision", "Table 19: the panel file gives only a short category per added gene (marker / DEG of a subpopulation); the selection criterion quoted in the response (edgeR LRT |log2FC| > 1, detected in > 30% of cells) is not recorded in the file and could not be verified here.")
    cats = p.selection_rationale.str.split(" - ").str[0].replace("", "(none)").value_counts().rename_axis("category").reset_index(name="n_genes")
    sheets = {"Gene_panel": p, "Selection_categories": cats}
    descr = {"Gene_panel": "The 366 genes of the Xenium panel with the selection annotation of the panel design file ('Marker - <population>' or 'DEGs - <subpopulation>'; subpopulation names of the design stage).",
             "Selection_categories": "Number of genes per selection category."}
    cols = {"Gene_panel": {"selection_rationale": "Annotation in the panel design file (blank if none).", "selection_class": "Annotated custom gene or no annotation."},
            "Selection_categories": {"category": "Selection category (Marker or DEGs).", "n_genes": "Number of genes."}}
    save_table(19, "Xenium gene panel", "Supplementary_Table_19_Xenium_gene_panel",
               "Genes of the 366-gene Xenium panel (hBrain base panel plus custom genes) with the reason each custom gene was selected.",
               "10x Genomics Xenium Human Brain base panel (266 genes) plus 100 custom genes, chosen by edgeR LRT |log2FC| > 1 and detection in > 30% of the cells of the target population. Selection categories as in the panel design.",
               "Fig. 1E-H and all Xenium analyses; Response to reviewer 1, comment 6 (panel sufficiency)",
               "xenium_panel/Z3DREH_hBrain_366g_gene_panel_FINAL_LIST.xlsx", sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- Table 20
def table20():
    sheets, descr, cols = {}, {}, {}
    B = R / "24_braak_stage"
    sheets["LB_stage_groups"] = csv(B / "stage_table.csv")
    sheets["LB_stage_program_scores"] = relabel_columns(csv(B / "program_scores_stage_tests.csv"))
    sheets["LB_stage_composition"] = csv(B / "composition_stage_contrasts.csv")
    sheets["LB_stage_donor_groups"] = relabel_columns(csv(B / "donor_group_by_stage.csv"))
    gv = csv(R / "19_braak" / "group_vs_stage_tests.csv")
    gv = relabel_columns(gv[gv.stage_column.isin(["lbd_braak", "nft_braak"])])
    sheets["Stage_vs_donor_group"] = gv
    cs = csv(R / "19_braak" / "composition_vs_stage_spearman.csv")
    sheets["Composition_vs_stage"] = cs[cs.stage_column.isin(["lbd_braak", "nft_braak"])]
    descr.update({"LB_stage_groups": "Number of donors per Lewy body (LB) stage group and brain bank.",
                  "LB_stage_program_scores": "Donor-level program scores (astrocyte/microglia UPR and Reactive) between LB stage groups: PD Braak 4-5 vs 3, each vs LB-0 controls (Mann-Whitney), with and without UPR-high samples.",
                  "LB_stage_composition": "Subpopulation CLR abundance (donor level) between LB stage groups (Mann-Whitney, BH within contrast).",
                  "LB_stage_donor_groups": "PD donors per LB stage group and donor-level group.",
                  "Stage_vs_donor_group": "LB Braak and NFT Braak stage by snRNA-seq donor group (Kruskal-Wallis; donor x region samples, PD and all).",
                  "Composition_vs_stage": "Subpopulation CLR abundance vs LB Braak / NFT Braak stage (Spearman; per region on samples, 'Both' averaged per donor; BH within stage column and region). The deprecated legacy 'Braak Stage' column is left out."})
    A = R / "20_amyloid"
    sheets["Thal_by_donor_group"] = anon_cols(relabel_columns(csv(A / "thal_by_group_tests.csv").loc[:, lambda x: ~x.columns.str.startswith("Unnamed")]), ["subset"])
    st = anon_cols(csv(A / "states_vs_thal_pd.csv"), ["subset"])
    sheets["States_vs_Thal_PD"] = st
    sheets["Amyloid_DEG_counts_edgeR"] = anon_cols(csv(A / "amyloid_deg_counts.csv"), ["subset"])
    sheets["Amyloid_DEG_counts_limma"] = csv(A / "limma_deg_counts.csv")
    descr.update({"Thal_by_donor_group": "Thal phase by donor group (donor level; PD donors and all donors): Thal-0 counts and medians per group, Fisher and permutation tests of each program vs the rest, Kruskal-Wallis of Thal, CERAD and NIA-AA A.",
                  "States_vs_Thal_PD": "State fractions and program scores vs Thal phase in PD donors (Spearman and OLS), with and without donor E8 (the amyloid-positive UPR-high donor); BH.",
                  "Amyloid_DEG_counts_edgeR": "Amyloid-positive vs amyloid-negative PD donors, edgeR pseudobulk per cell type and region (binary, ordinal and group-adjusted models): genes tested and DEGs at FDR < 0.05.",
                  "Amyloid_DEG_counts_limma": "Genome-wide limma-voom (regions pooled, donor blocking), amyloid-positive vs negative, PD only and all donors: genes, DEGs at FDR < 0.05 / 0.10, genes at p < 0.001."})
    T = R / "35_th"
    sheets["TH_PD_vs_control"] = csv(T / "th_pd_vs_control.csv")
    sheets["TH_by_donor_group"] = relabel_values(csv(T / "th_by_donor_group.csv"), ["final_group"])
    sheets["TH_vs_glial_states"] = csv(T / "th_vs_glial_states.csv")
    sheets["TH_vs_pathology"] = csv(T / "th_vs_pathology.csv")
    descr.update({"TH_PD_vs_control": "Striatal TH+ area (%), PD vs control per region (all 16 IHC donors and the sequenced cohort; Mann-Whitney).",
                  "TH_by_donor_group": "TH+ area of the PD samples by snRNA-seq donor group (Kruskal-Wallis).",
                  "TH_vs_glial_states": "TH+ area vs 13 subpopulation CLR abundances and 4 program scores, region-matched (PD samples: Spearman; all samples: partial Spearman adjusted for condition; BH within family), with and without the A7 caudate ROI.",
                  "TH_vs_pathology": "TH+ area vs region-matched LB density, LB Braak, NFT Braak and SN depigmentation (Spearman; sample or donor level)."})
    nig = csv(R / "08_composition" / "state_vs_nigral_pathology.csv")
    sheets["States_vs_nigral_LB_density"] = nig
    descr["States_vs_nigral_LB_density"] = "PD donor x region samples: state abundance vs substantia nigra pallor, LB Braak and striatal LB density (Spearman, BH). Sample level: donors profiled in both regions contribute two samples."
    note("needs decision", "Table 20: no dedicated LB-density results file exists (CHANGELOG has no 'LB density' analysis step); LB density enters only results/08_composition/state_vs_nigral_pathology.csv (included, sample-level: donors with both regions counted twice, the same issue corrected for step 19 on 2026-10-30), results/35_th/th_vs_pathology.csv (included) and the donor-level tests of Extended Data Table 12.")
    S = R / "32_sex_upr"
    sbs = csv(S / "sex_by_scheme.csv")
    sbs["program"] = sbs.program.replace({"UPR": "UPR-high"})
    sheets["Sex_by_scheme"] = sbs
    sheets["Sex_effect_sizes_PD"] = csv(S / "sex_effect_sizes_pd.csv")
    sheets["Sex_own_cohort"] = csv(S / "sex_own_cohort.csv")
    sheets["Sex_scores_external"] = csv(S / "sex_scores.csv")
    sheets["Sex_composition_external"] = csv(S / "sex_composition.csv")
    slt = csv(S / "sex_label_transfer.csv")
    slt_stale = mtime(R / "14_fullard_projection" / "Astrocytes_fullard_transfer_pd_vs_ctrl.csv") < COUNTS_FIX_DATE
    if slt_stale:
        slt = slt[slt.celltype != "Astrocytes"]
    sheets["Sex_label_transfer"] = slt
    descr.update({"Sex_by_scheme": "Male fraction of PD UPR-high and Reactive samples per classification scheme vs all PD samples (Fisher).",
                  "Sex_effect_sizes_PD": "Cohen's d (male minus female) of the donor UPR and Reactive scores of PD donors in this study and five external cohorts (Mann-Whitney p).",
                  "Sex_own_cohort": "This study: donor program scores by sex (all donors and PD).",
                  "Sex_scores_external": "External cohorts: program scores by sex (all donors, PD, controls; unadjusted and adjusted for PD status).",
                  "Sex_composition_external": "Donors by sex and condition in the external cohorts.",
                  "Sex_label_transfer": "Transferred-state fractions by sex (Fullard, Menon)." + (" Microglia only: astrocyte transfer pending re-run (see Table 18)." if slt_stale else "")})
    G = R / "39_genetics"
    cg = csv(G / "carriers_by_group.csv")
    cg["group"] = cg.group.replace(GROUP_LAB)
    tg = csv(G / "tests.csv")
    for c in ["test", "table", "medians"]:
        tg[c] = tg[c].map(lambda s: relabel_text(s) if isinstance(s, str) else s)
    sheets["Genetics_carriers_by_group"] = cg
    sheets["Genetics_tests"] = tg
    sheets["Genetics_bank_background"] = csv(G / "brain_bank_background_rates.csv")
    sheets["Genetics_coverage_by_bank"] = csv(G / "coverage_by_bank.csv")
    descr.update({"Genetics_carriers_by_group": "Donors with genetic data per donor-level group and condition: donors assessed and carriers of GBA1 variants, LRRK2 (full gene / G2019S) and SNCA (per-donor results in Extended Data Table 1).",
                  "Genetics_tests": "Probability of observing 0 GBA1 carriers among the genotyped PD donors at the brain-bank and literature carrier rates (binomial); APOE e4 and age at onset by donor group.",
                  "Genetics_bank_background": "Carrier rates in the whole Parkinson's UK brain bank (NBA and WGS resources).",
                  "Genetics_coverage_by_bank": "Genetic data available per brain bank (any genotype, WGS, NBA, LRRK2 array, APOE)."})
    cols = {"LB_stage_groups": {"stage_group": "LB stage group.", "Harvard": "Donors, Harvard.", "NIH": "Donors, NIH.", "UK-BB": "Donors, UK-BB.", "All": "All donors."},
            "LB_stage_program_scores": {"excluding_UPR-high_samples": "UPR-high samples excluded.", "median_a": "Median, first group.", "median_b": "Median, second group.",
                                        "n_a": "Donors, first group.", "n_b": "Donors, second group."},
            "LB_stage_composition": {"n_a": "Donors, first group.", "n_b": "Donors, second group.", "clr_diff": "Difference of the mean CLR."},
            "LB_stage_donor_groups": {"stage_group": "LB stage group.", "Homeostatic": "Homeostatic donors.", "Reactive": "Reactive donors.", "UPR-high": "UPR-high donors."},
            "Stage_vs_donor_group": {"stage_column": "Stage variable.", "units": "Samples included (PD or all).", "n_missing": "Samples without stage.",
                                     "median_Homeostatic": "Median stage, Homeostatic.", "median_Reactive": "Median stage, Reactive.", "median_UPR-high": "Median stage, UPR-high.",
                                     "p_kruskal": "Kruskal-Wallis p."},
            "Composition_vs_stage": {"stage_column": "Stage variable."},
            "Thal_by_donor_group": {"n_with_thal": "Donors with Thal phase.", "n_missing_thal": "Donors without.", "KW_thal_p": "Kruskal-Wallis p, Thal.",
                                    "KW_cerad_p": "Kruskal-Wallis p, CERAD.", "KW_niaaa_a_p": "Kruskal-Wallis p, NIA-AA A score.",
                                    "KW_niaaa_b_p": "Kruskal-Wallis p, NIA-AA B score.", "KW_nft_braak_p": "Kruskal-Wallis p, NFT Braak stage.",
                                    **{f"{g}_thal0": f"{g} donors with Thal 0 / all {g} donors." for g in ["UPR-high", "Reactive", "Homeostatic"]},
                                    **{f"{g}_median_thal": f"Median Thal phase, {g}." for g in ["UPR-high", "Reactive", "Homeostatic"]},
                                    **{f"fisher_{g}_vs_rest_OR_thal0": f"Fisher odds ratio of Thal 0, {g} vs rest." for g in ["UPR-high", "Reactive"]},
                                    **{f"fisher_{g}_vs_rest_p": f"Fisher p, {g} vs rest." for g in ["UPR-high", "Reactive"]},
                                    **{f"perm_{g}_vs_rest_mean_thal_diff": f"Difference in mean Thal, {g} vs rest." for g in ["UPR-high", "Reactive"]},
                                    **{f"perm_{g}_vs_rest_p_two_sided": f"Permutation p (two-sided), {g} vs rest." for g in ["UPR-high", "Reactive"]}},
            "States_vs_Thal_PD": {"ols_beta_thal": "OLS coefficient of Thal phase.", "ols_p_thal": "p of the OLS coefficient."},
            "Amyloid_DEG_counts_edgeR": {"model": "Model (binary, ordinal, group-adjusted).", "n_tested": "Genes tested.", "n_FDR05": "DEGs at FDR < 0.05.",
                                         "n_up_in_amyloid": "DEGs up in amyloid-positive donors.", "n_amyloid_pos": "Amyloid-positive samples.", "n_amyloid_neg": "Amyloid-negative samples."},
            "Amyloid_DEG_counts_limma": {"model": "Donors included (ALL or PD).", "n_genes": "Genes tested.", "n_FDR05": "Genes at FDR < 0.05.", "n_FDR10": "Genes at FDR < 0.10.",
                                         "n_p001": "Genes at p < 0.001.", "n_samples": "Samples.", "donors_pos": "Amyloid-positive donors.", "donors_neg": "Amyloid-negative donors.",
                                         "donor_corr": "duplicateCorrelation consensus within-donor correlation."},
            "TH_by_donor_group": {"final_group": "snRNA-seq donor group of the sample.", "size": "Samples.", "median": "Median TH+ area (%).", "min": "Minimum.", "max": "Maximum.", "p_kruskal": "Kruskal-Wallis p."},
            "TH_vs_glial_states": {"feature": "Subpopulation CLR or program score.", "family": "Feature family.", "without_A7_caudate": "A7 caudate ROI excluded.",
                                   "rho_pd": "Spearman rho, PD samples.", "p_pd": "p, PD samples.", "n_all": "All samples.", "rho_partial_all": "Partial Spearman rho adjusted for condition, all samples.",
                                   "p_partial_all": "p of the partial correlation.", "q_pd": "BH q, PD samples.", "q_partial_all": "BH q, all samples."},
            "TH_vs_pathology": {"level": "Sample or donor level."},
            "States_vs_nigral_LB_density": {"covariate": "Covariate (sn_pallor: SN depigmentation; lbd_braak; lb_density: striatal LB density)."},
            "Sex_by_scheme": {"scheme": "Classification scheme.", "n_pd_samples": "PD samples.", "male": "Male PD samples in the program group.", "female": "Female PD samples in the program group.",
                              "male_frac_all_pd": "Male fraction of all PD samples.", "p_fisher": "Fisher p (program group vs other PD samples).", "male_frac": "Male fraction of the program group."},
            "Sex_effect_sizes_PD": {"d": "Cohen's d, male minus female.", "n_m": "Male donors.", "n_f": "Female donors."},
            "Sex_own_cohort": {"n_male": "Male donors.", "n_female": "Female donors.", "diff": "Mean difference male minus female.", "d": "Cohen's d."},
            "Sex_scores_external": {"n_male": "Male donors.", "n_female": "Female donors.", "mean_diff_male_minus_female": "Mean difference.", "cohen_d": "Cohen's d.",
                                    "beta_adj": "Adjusted coefficient of male sex.", "p_adj": "p of beta_adj.", "adjusted_for": "Covariates of the adjusted model."},
            "Sex_composition_external": {"male_pd": "Male PD donors.", "female_pd": "Female PD donors.", "male_ctrl": "Male controls.", "female_ctrl": "Female controls."},
            "Sex_label_transfer": {"state": "Transferred state.", "n_male": "Male donors.", "n_female": "Female donors.", "mean_male": "Mean fraction, male.", "mean_female": "Mean fraction, female.",
                                   "cohen_d": "Cohen's d.", "p_adj_for_PD": "p adjusted for PD status."},
            "Genetics_carriers_by_group": {"group": "Donor-level snRNA-seq group.", "GBA1_assessed": "Donors with GBA1 assessed.", "GBA1_carriers": "GBA1 carriers.",
                                           "LRRK2_full_gene": "Donors with full-gene LRRK2 data (WGS).", "LRRK2_G2019S_assessed": "Donors with G2019S assessed.",
                                           "LRRK2_G2019S": "G2019S carriers.", "SNCA_assessed": "Donors with SNCA assessed (WGS)."},
            "Genetics_tests": {"test": "Test.", "rate": "Carrier rate assumed.", "expected_carriers": "Expected carriers.", "table": "Contingency table.",
                               "medians": "Medians per group.", "n_onset_lt50": "PD donors with onset < 50 years.", "min_onset": "Earliest onset (years)."},
            "Genetics_bank_background": {"resource": "Genotyping resource.", "donors": "Donor set.", "GBA1_carriers": "GBA1 carriers.", "LRRK2_G2019S_carriers": "G2019S carriers.",
                                         "LRRK2_pathogenic_carriers": "Pathogenic LRRK2 carriers.", "GBA1_rate": "GBA1 carrier rate."},
            "Genetics_coverage_by_bank": {"origin": "Brain bank.", "any_genotype": "Donors with any genotype.", "wgs": "WGS.", "nba": "NBA.", "lrrk2_array": "LRRK2 array.", "apoe": "APOE genotype."}}
    save_table(20, "Neuropathological and clinical correlates", "Supplementary_Table_20_Neuropathology_correlates",
               "Lewy body stage, amyloid (Thal), striatal dopaminergic terminal loss (TH immunohistochemistry), Lewy body density, sex and genetics in relation to glial composition, the program scores and the donor groups (analyses not covered by Extended Data Table 12).",
               "Lewy body Braak stage: donor-level contrasts and stage vs donor groups and composition (donors profiled in both regions counted once). Thal phase: state fractions and scores vs Thal in PD, and amyloid differential expression (edgeR and limma-voom). TH: TH+ area vs groups and pathology. Nigral pathology and LB density vs state fractions. Sex: program scores and transferred-state fractions by sex. Genetics: carriers by donor group and brain-bank background rates. Donor E8 = the amyloid-positive UPR-high donor.",
               "Response to reviewer 1, comments 4 and 10; Response to reviewer 2, comment 1 and minor 4; Fig. 6B (composition vs LB stage); Extended Data Fig. 8 (amyloid)",
               "results/24_braak_stage/*.csv; results/19_braak/group_vs_stage_tests.csv, composition_vs_stage_spearman.csv; results/20_amyloid/thal_by_group_tests.csv, states_vs_thal_pd.csv, amyloid_deg_counts.csv, limma_deg_counts.csv; results/35_th/th_*.csv; results/08_composition/state_vs_nigral_pathology.csv; results/32_sex_upr/*.csv; results/39_genetics/{carriers_by_group,tests,brain_bank_background_rates,coverage_by_bank}.csv",
               sheets, descr, cols)


# ----------------------------------------------------------------------------------------------- audit + index
def audit():
    """Every output cell: raw donor IDs (string pattern, or integer-valued cells in ID-like columns) -> report."""
    pat = re.compile(r"(?<![A-Za-z0-9.])(" + "|".join(RAW_IDS + [raw("X1")]) + r")(?![0-9.])")
    skip_cols = {"Overlap", "Genes", "genes", "Term", "terms", "leading_edge", "shared_genes", "Lead_genes", "names"}
    hits = []
    for f in sorted(OUT.glob("Supplementary_Table_*.xlsx")):
        wb = openpyxl.load_workbook(f, read_only=True)
        for s in wb.sheetnames:
            hdr = None
            for i, row in enumerate(wb[s].iter_rows(values_only=True)):
                if i == 0:
                    hdr = row
                for j, v in enumerate(row):
                    h = hdr[j] if hdr and j < len(hdr) else None
                    if isinstance(v, str) and h not in skip_cols and pat.search(v):
                        hits.append((f.name, s, h, v[:60]))
                    elif isinstance(v, (int, float)) and h in ID_COLS and float(v).is_integer() and str(int(v)) in ANON_DONOR_IDS:
                        hits.append((f.name, s, h, v))
    print(f"audit: {len(hits)} possible raw donor IDs", flush=True)
    for h in hits[:50]:
        print("   ", h)
    return hits


# ----------------------------------------------------------------------------------------------- Table 21
def table21():
    """GO Biological Process enrichment of the DEG overlap (Venn) categories: Fig. 5B call-outs, ED9C (glia) and
    ED11D (neurons) dot plots. Split out of Table 15 on 2026-11-23."""
    gg = csv(R / "28_fig4_de" / "go_bp_venn_categories_mast_re.csv")
    gn = csv(R / "58_fig5abc" / "go_bp_venn_categories_neurons.csv")
    print(f"  table 21: GO glia {len(gg)} rows -> {(gg['P-value'] < 0.05).sum()} with P < 0.05; neurons {len(gn)} -> {(gn['P-value'] < 0.05).sum()}")
    first = ["cell_type", "Category", "n_genes", "Term"]
    order = lambda d: d[first + [c for c in d.columns if c not in first]].sort_values(["cell_type", "Category", "P-value"])
    sheets = {"Fig5B_callouts_glia": csv(R / "58_fig5abc" / "venn_go_callouts_go.csv"),
              "ED11_callouts_neurons": csv(R / "58_fig5abc" / "venn_go_callouts_neurons.csv"),
              "ED9C_dotplot_glia": order(csv(R / "58_fig5abc" / "go_dotplot_terms_glia.csv").drop(columns="Gene_set")),
              "ED11D_dotplot_neurons": order(csv(R / "58_fig5abc" / "go_dotplot_terms_neurons.csv").drop(columns="Gene_set")),
              "GO_BP_all_glia": order(gg[gg["P-value"] < 0.05].drop(columns="Gene_set")),
              "GO_BP_all_neurons": order(gn[gn["P-value"] < 0.05].drop(columns="Gene_set"))}
    descr = {"Fig5B_callouts_glia": "Text of the Fig. 5B call-outs per glial cell type and Venn category: top GO BP terms (adjusted P < 0.05; otherwise the top nominal term with P < 0.01, marked 'nominal'; otherwise the leading genes).",
             "ED11_callouts_neurons": "The same call-outs for the neuronal Venn diagrams (MSN-M, MSN-S and four interneuron types; Extended Data Fig. 11A).",
             "ED9C_dotplot_glia": "Every dot of the glial GO dot plots (Extended Data Fig. 9C; astrocytes, microglia, oligodendrocytes, OPCs): the top 3 terms (adjusted P < 0.05) of each Venn category, with their values in all categories of that cell type (selected_top3 = TRUE where the term was selected).",
             "ED11D_dotplot_neurons": "Every dot of the neuronal GO dot plots (Extended Data Fig. 11D), selected as for the glia.",
             "GO_BP_all_glia": "All GO BP terms with nominal P < 0.05 for every glial Venn category with >= 5 genes (background = genes tested in the cell type).",
             "GO_BP_all_neurons": "All GO BP terms with nominal P < 0.05 for every neuronal Venn category with >= 5 genes (background = all genes of the GO library, because the neuronal DE tables contain DEGs only)."}
    go_cols = {"Term": "GO Biological Process 2023 term.", "Overlap": "Category genes in the term / term size.", "P-value": "Fisher exact p value (Enrichr).",
               "Adjusted P-value": "Benjamini-Hochberg adjusted p value, within cell type x category.", "Odds Ratio": "Odds ratio.",
               "Combined Score": "Enrichr combined score (ln p x z).", "Genes": "Category genes in the term.", "Category": "Venn overlap category (PD Unique, PD + Reactive, PD + UPR, PD + All, Reactive Unique, UPR Unique, UPR + Reactive).",
               "n_genes": "Number of genes in the category (GO input).", "n_overlap": "Number of category genes in the term.",
               "selected_top3": "TRUE if the term is among the 3 most significant (adjusted P < 0.05) of this category; FALSE: value shown for comparison in another category."}
    cc = {"category": "Venn overlap category.", "n": "Genes in the category.", "kind": "GO (adjusted P < 0.05), nominal GO (P < 0.01) or genes.",
          "terms": "Terms shown in the call-out.", "genes": "Representative genes shown.", "padj": "Adjusted p of the top term.", "p": "Nominal p of the top term."}
    cols = {k: go_cols for k in ["ED9C_dotplot_glia", "ED11D_dotplot_neurons", "GO_BP_all_glia", "GO_BP_all_neurons"]}
    cols.update({"Fig5B_callouts_glia": cc, "ED11_callouts_neurons": cc})
    save_table(21, "GO enrichment of the differentially expressed gene overlap categories", "Supplementary_Table_21_GO_enrichment_DEG_overlaps",
               "Gene Ontology Biological Process over-representation of the genes unique to or shared between the PD vs control, UPR-high vs Homeostatic and Reactive vs Homeostatic comparisons (Venn categories of Fig. 5B) in astrocytes, microglia, oligodendrocytes, OPCs and six neuronal types: terms shown in the Fig. 5B call-outs and in the dot plots of Extended Data Fig. 9C and 11D, and all nominally enriched terms.",
               "DEGs (MAST with a donor x region random intercept; FDR < 0.05) were assigned to Venn categories (universe: |log2FC| >= 1 in any comparison; membership: |log2FC| >= 0.5 in the comparison; pseudogene-like IDs removed; Extended Data Table 15). For each category with >= 5 genes (ribosomal and mitochondrial transcripts removed), over-representation was tested with gseapy enrich (Fisher exact test) against GO_Biological_Process_2023 (Enrichr), with the genes tested in the cell type as background for glia and the GO library genes for neurons; BH correction within each cell type x category. Dot plots: the 3 most significant terms (adjusted P < 0.05) per category; dot size, gene ratio; colour, -log10 adjusted P.",
               "Fig. 5B; Extended Data Fig. 9C, 11A, 11D; Methods (functional enrichment)",
               "results/28_fig4_de/go_bp_venn_categories_mast_re.csv (script 28); results/58_fig5abc/go_bp_venn_categories_neurons.csv, venn_go_callouts_*.csv (script 58), go_dotplot_terms_{glia,neurons}.csv (script 58c)",
               sheets, descr, cols)


def main():
    table1()
    copy_tables()
    for fn in (table13, table14, table15, table16, table17, table18, table19, table20, table21):
        fn()
    order = pd.DataFrame(INDEX)
    order["n"] = order.table.str.extract(r"(\d+)$").astype(int)
    order = order.sort_values("n", kind="stable").drop(columns="n")
    order.to_excel(OUT / "Supplementary_Tables_index.xlsx", index=False)
    hits = audit()
    print("\nSUMMARY")
    for f in sorted(OUT.glob("Supplementary_Table_*.xlsx")):
        n = order[order.file == f.name].shape[0]
        print(f"  {f.name}: {n} data sheets + Legend, {f.stat().st_size / 1e6:.2f} MB")
    print("\nNOTES")
    for k, t in NOTES:
        print(f"  [{k}] {t}")
    assert all(f.stat().st_size < 100e6 for f in OUT.glob("*.xlsx"))
    if hits:
        raise SystemExit("raw donor IDs found - see audit")


if __name__ == "__main__":
    main()
