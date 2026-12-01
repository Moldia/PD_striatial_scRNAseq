"""R2.1 — genetic data available for the 56 donors and GBA1 / LRRK2 / SNCA carrier status by donor group.

Inputs (unpublished brain-bank genetics; copied from the reports_uk package, 2026-10-22, into revision/genetics_uk_import/):
* IBB_NBA_WGS_report_May2025.xlsx (Parkinson's UK Brain Bank, ~400 donors):
    - IBB_WGS_list: donors with whole-genome sequencing (WGS)
    - IBB_WGS_variant_list: rare (gnomAD v4.1 AF < 0.5%) coding variants in PD / neurodegeneration genes, incl. GBA1 and
      LRRK2 (CNVs not called, so SNCA multiplications are not assessed)
    - IBB_NBA: NeuroBooster array carriers (GBA1, LRRK2 G2019S, PRKN); a donor listed without mutation = no carrier
* LRRK2 mutations cases.xlsx: 5-SNP LRRK2 genotyping (rs34637584 = G2019S plus 4 coding SNPs), wide per-genotype lists
* metadata v3 (APOE genotype for Harvard donors; NIH-reported genetic diagnosis)
Donor groups: results/04_group_sensitivity/donor_level_groups.csv (revised groups; UPR if either region UPR, etc.).

Outputs: results/39_genetics/ (donor table, background carrier rates, tests).
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, REV, load_metadata, anon  # noqa: E402

GEN = REV / "genetics_uk_import" / "reports_uk"
OUT = RESULTS / "39_genetics"
OUT.mkdir(parents=True, exist_ok=True)
CORE = {"GBA": "GBA1", "GBA1": "GBA1", "LRRK2": "LRRK2", "SNCA": "SNCA"}
G2019S = "rs34637584"


def key(s):
    """Brain-bank ids differ in zero padding across files (e.g. PD00nn / PDnn, PDC00n / PDCn)."""
    s = str(s).strip()
    m = re.match(r"^([A-Za-z]+)0*(\d+)$", s)
    return m.group(1).upper() + m.group(2) if m else s


# ---- genetics resources ------------------------------------------------------------------------------------------
ibb = pd.read_excel(GEN / "IBB_NBA_WGS_report_May2025.xlsx", sheet_name=None)
wgs = set(ibb["IBB_WGS_list"]["brain_bank_id"].map(key))
nba = ibb["IBB_NBA"].assign(k=lambda d: d["mdgap_id"].map(key)).drop_duplicates("k").set_index("k")
nba_calls = nba[["mutation_1", "mutation_2"]].apply(lambda r: [x for x in r.dropna()], axis=1)
var = ibb["IBB_WGS_variant_list"].assign(k=lambda d: d["brain_bank_id"].map(key))
var["gene"] = var["Gene.refGene"].replace({"GBA": "GBA1"})

arr = pd.read_excel(GEN / "LRRK2 mutations cases.xlsx", sheet_name="LRRK2_mutations_case")   # rows: SNP, genotype, n, ids
meaning = pd.read_excel(GEN / "LRRK2 mutations cases.xlsx", sheet_name="SNPs meaning", header=None)
meaning = dict(zip(meaning[0], meaning[2]))
lrrk2_array = {}
for c in arr.columns:
    snp, geno = arr[c].iloc[0], str(arr[c].iloc[1]).split()[0]   # homoMinor / hetero / homoMajor
    for v in arr.iloc[3:][c].dropna():
        lrrk2_array.setdefault(key(v), {})[snp] = geno

# ---- background carrier rates in the whole brain bank (PD donors = ids 'PD<number>') ------------------------------
nb = ibb["IBB_NBA"].copy()
nb["is_pd"] = nb["mdgap_id"].astype(str).str.match(r"^PD\d")
nb["gba1"] = nb[["mutation_1", "mutation_2"]].astype(str).apply(lambda r: r.str.contains("GBA1").any(), axis=1)
nb["g2019s"] = nb[["mutation_1", "mutation_2"]].astype(str).apply(lambda r: r.str.contains("G2019S").any(), axis=1)
wl = ibb["IBB_WGS_list"].assign(k=lambda d: d["brain_bank_id"].map(key))
wl["is_pd"] = wl["brain_bank_id"].astype(str).str.match(r"^PD\d")
wpd = set(wl.loc[wl.is_pd, "k"])
wgs_gba_pd = var[(var.gene == "GBA1") & var.k.isin(wpd)].k.nunique()
wgs_lrrk2_path = var[(var.gene == "LRRK2") & var.k.isin(wpd)
                     & var["Clinvar_significance"].astype(str).str.contains("Pathogenic")].k.nunique()
background = pd.DataFrame([
    {"resource": "NBA", "donors": "PD", "n": int(nb.is_pd.sum()), "GBA1_carriers": int(nb[nb.is_pd].gba1.sum()),
     "LRRK2_G2019S_carriers": int(nb[nb.is_pd].g2019s.sum())},
    {"resource": "NBA", "donors": "all", "n": len(nb), "GBA1_carriers": int(nb.gba1.sum()),
     "LRRK2_G2019S_carriers": int(nb.g2019s.sum())},
    {"resource": "WGS", "donors": "PD", "n": len(wpd), "GBA1_carriers": wgs_gba_pd,
     "LRRK2_G2019S_carriers": np.nan, "LRRK2_pathogenic_carriers": wgs_lrrk2_path},
])
background["GBA1_rate"] = background.GBA1_carriers / background.n
background.to_csv(OUT / "brain_bank_background_rates.csv", index=False)

# ---- per-donor table (56 donors) -----------------------------------------------------------------------------------
meta = load_metadata()
grp = pd.read_csv(RESULTS / "04_group_sensitivity" / "donor_level_groups.csv", dtype={"Subject": str}).set_index("Subject")
rows = []
for s, r in meta.iterrows():
    k = key(s) if r["origin"] == "UK-BB" else None
    has_wgs = k in wgs if k else False
    has_nba = k in nba.index if k else False
    arrg = lrrk2_array.get(k, {}) if k else {}
    v = var[var.k == k] if k else var.iloc[:0]
    nba_mut = nba_calls.get(k, []) if has_nba else []
    gba_var = v[v.gene == "GBA1"]
    gba1 = ("carrier" if len(gba_var) or any("GBA1" in m for m in nba_mut) else
            "non-carrier (WGS)" if has_wgs else "non-carrier (NBA)" if has_nba else "not assessed")
    lr_var = v[v.gene == "LRRK2"]
    g2019s_arr = arrg.get(G2019S)
    lrrk2 = ("G2019S carrier" if any("G2019S" in m for m in nba_mut) or g2019s_arr in ("hetero", "homoMinor") else
             "rare variant (VUS)" if len(lr_var) else
             "non-carrier (WGS)" if has_wgs else
             "non-carrier (G2019S)" if has_nba or g2019s_arr else "not assessed")
    snca = ("carrier" if (v.gene == "SNCA").any() else "no point variant (WGS)" if has_wgs else "not assessed")
    other = v[~v.gene.isin(["GBA1", "LRRK2", "SNCA"])]
    rows.append({
        "Subject": s, "code": anon(s), "origin": r["origin"], "condition": r["condition"], "sex": r["sex"],
        "group": grp.loc[s, "donor_group_revised"] if s in grp.index else np.nan,
        "age": r["age"], "age_onset": r["age_onset"], "lb_type": r["consensus_lb"], "lbd_braak": r["lbd_braak"],
        "APOE": r["APOE"], "apoe4_carrier": r["apoe4_carrier"],
        "nih_genetic_diagnosis": r.get("Genetic Diagnosis (NIH-reported)"),
        "wgs": has_wgs, "nba": has_nba, "lrrk2_array": bool(arrg),
        "GBA1": gba1, "LRRK2": lrrk2, "SNCA": snca,
        "LRRK2_variants": "; ".join(lr_var["Protein_change"].astype(str)),
        "LRRK2_array_het": "; ".join(f"{snp} ({meaning.get(snp, '')})" for snp, g in arrg.items()
                                     if g in ("hetero", "homoMinor")),
        "other_rare_variants": "; ".join(other["gene"] + " " + other["Protein_change"].astype(str) + " ["
                                         + other["Clinvar_significance"].astype(str) + "]"),
        "PRKN_pathogenic": bool(((other.gene == "PRKN") & other["Clinvar_significance"].astype(str)
                                 .str.contains("Pathogenic")).any()) or any("PRKN" in m for m in nba_mut),
    })
d = pd.DataFrame(rows)
d["any_genotype"] = d.wgs | d.nba | d.lrrk2_array
d.to_csv(OUT / "donor_genetics.csv", index=False)

# ---- summaries and tests -----------------------------------------------------------------------------------------
cov = d.groupby("origin").agg(n=("Subject", "size"), any_genotype=("any_genotype", "sum"), wgs=("wgs", "sum"),
                              nba=("nba", "sum"), lrrk2_array=("lrrk2_array", "sum"),
                              apoe=("APOE", lambda x: x.notna().sum()))
cov.to_csv(OUT / "coverage_by_bank.csv")
by_group = (d[d.any_genotype].groupby(["group", "condition"])
            .agg(n=("Subject", "size"), GBA1_assessed=("GBA1", lambda x: (x != "not assessed").sum()),
                 GBA1_carriers=("GBA1", lambda x: (x == "carrier").sum()),
                 LRRK2_full_gene=("LRRK2", lambda x: x.isin(["non-carrier (WGS)", "rare variant (VUS)"]).sum()),
                 LRRK2_G2019S_assessed=("LRRK2", lambda x: (x != "not assessed").sum()),
                 LRRK2_G2019S=("LRRK2", lambda x: (x == "G2019S carrier").sum()),
                 SNCA_assessed=("SNCA", lambda x: (x != "not assessed").sum())))
by_group.to_csv(OUT / "carriers_by_group.csv")

tests = []
# probability of observing no GBA1 carrier among the genotyped PD donors, at the brain-bank and literature rates
pd_gba = d[(d.condition == "PD") & (d.GBA1 != "not assessed")]
n_pd = len(pd_gba)
bank_rate = background.loc[(background.resource == "NBA") & (background.donors == "PD"), "GBA1_rate"].item()
for label, p in [("brain bank (NBA, PD donors)", bank_rate), ("literature 10%", 0.10), ("literature 15%", 0.15)]:
    tests.append({"test": f"P(0 GBA1 carriers in {n_pd} genotyped PD donors | rate {label})", "rate": p,
                  "expected_carriers": n_pd * p, "p": (1 - p) ** n_pd})
# APOE e4 by group (all donors with APOE; PD-associated groups vs Other)
a = d.dropna(subset=["apoe4_carrier"])
a = a[a.group.isin(["UPR", "Reactive", "Other"])]
ct = pd.crosstab(a.group, a.apoe4_carrier)
tests.append({"test": "APOE e4 carriage across UPR / Reactive / Other (chi-square, Monte-Carlo-free)",
              "n": len(a), "p": stats.chi2_contingency(ct)[1] if ct.shape == (3, 2) else np.nan,
              "table": ct.to_dict()})
for g in ["UPR", "Reactive"]:
    t = pd.crosstab(a.group == g, a.apoe4_carrier).values
    tests.append({"test": f"APOE e4 {g} vs rest (Fisher)", "n": len(a), "p": stats.fisher_exact(t)[1]})
# age at onset by group (PD donors); early onset (< 50 y) as a proxy of monogenic PD
o = d[(d.condition == "PD") & d.age_onset.notna() & d.group.isin(["UPR", "Reactive", "Other"])]
tests.append({"test": "age at onset across UPR / Reactive / Other PD donors (Kruskal-Wallis)", "n": len(o),
              "p": stats.kruskal(*[o.loc[o.group == g, "age_onset"] for g in ["UPR", "Reactive", "Other"]]).pvalue,
              "medians": o.groupby("group").age_onset.median().to_dict(),
              "n_onset_lt50": int((o.age_onset < 50).sum()), "min_onset": o.age_onset.min()})
pd.DataFrame(tests).to_csv(OUT / "tests.csv", index=False)

print(cov.to_string(), "\n")
print(background.to_string(), "\n")
print(by_group.to_string(), "\n")
print(pd.DataFrame(tests).to_string())
print(d[d.any_genotype][["code", "Subject", "condition", "sex", "group", "wgs", "nba", "lrrk2_array", "GBA1", "LRRK2",
                         "SNCA", "LRRK2_variants", "LRRK2_array_het", "other_rare_variants"]].to_string())
print(d.groupby(["origin", "nih_genetic_diagnosis"], dropna=False).size())
print(o[["code", "group", "age_onset", "lb_type"]].sort_values("group").to_string())
