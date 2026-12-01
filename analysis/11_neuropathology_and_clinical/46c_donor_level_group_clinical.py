"""46c. Donor-level comparison of clinical and pathological variables between the donor groups (R2, clinical meaning of the donor groups).

The sample-level tests of step 12 (and Response Figures 3 and 11I-L) use donor x region samples, so donor-level values enter twice for donors
profiled in both regions. Here every PD donor counts once: donor group = UPR-associated if either region is UPR-high, otherwise Reactive if either
region is Reactive, otherwise Other (04_group_sensitivity/donor_level_groups.csv; the rule of Response Figures 4 and 21).
Variables (extended_data_table1_donors.csv): age at death, post-mortem interval, disease duration, age at onset, LB Braak, NFT Braak, Thal, CERAD,
nigral depigmentation, LB density; categorical: sex, brain bank, APOE e4, CVD, deep brain stimulation/pallidotomy, infection/sepsis.
Tests: Kruskal-Wallis across the three groups (numeric) or Fisher/chi-square (categorical), plus UPR vs rest and Reactive vs rest
(Mann-Whitney U / Fisher). BH over all tests of the family (omnibus tests).
Outputs results/46_menon_clinical/donor_level_group_tests.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

OUT = RESULTS / "46_menon_clinical"
NUM = ["age", "pmi_h", "disease_duration", "age_onset", "lbd_braak", "nft_braak", "thal", "cerad", "sn_pallor", "lb_density"]
CAT = ["sex", "origin", "APOE4", "cvd", "flag_dbs_or_pallidotomy", "flag_infection_sepsis"]


def main():
    t = pd.read_csv(RESULTS / "01_metadata" / "extended_data_table1_donors.csv")
    g = pd.read_csv(RESULTS / "04_group_sensitivity" / "donor_level_groups.csv")[["Subject", "donor_group_revised"]]
    d = t.merge(g, on="Subject", how="inner")
    d = d[(d.condition == "PD") & d.donor_group_revised.isin(["UPR", "Reactive", "Other"])].copy()   # 2 PD donors are unclassified in both regions
    d["APOE4"] = d.APOE.astype(str).str.contains("4").where(d.APOE.notna()).astype(float)
    for c in NUM:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    print(d.donor_group_revised.value_counts().to_dict())
    rows = []
    for v in NUM:
        q = d.dropna(subset=[v])
        grp = {k: x[v].values for k, x in q.groupby("donor_group_revised")}
        if len(grp) < 2 or q[v].nunique() < 2:
            continue
        p = stats.kruskal(*grp.values()).pvalue
        rec = dict(variable=v, kind="numeric", n=len(q), n_UPR=len(grp.get("UPR", [])), n_Reactive=len(grp.get("Reactive", [])), n_Other=len(grp.get("Other", [])),
                   median_UPR=np.median(grp["UPR"]) if "UPR" in grp else np.nan, median_Reactive=np.median(grp["Reactive"]) if "Reactive" in grp else np.nan,
                   median_Other=np.median(grp["Other"]) if "Other" in grp else np.nan, p_omnibus=p)
        for k in ["UPR", "Reactive"]:
            if k in grp and len(np.concatenate([x for kk, x in grp.items() if kk != k])):
                rec[f"p_{k}_vs_rest"] = stats.mannwhitneyu(grp[k], np.concatenate([x for kk, x in grp.items() if kk != k])).pvalue
        rows.append(rec)
    for v in CAT:
        q = d.dropna(subset=[v])
        ct = pd.crosstab(q.donor_group_revised, q[v].astype(str))
        if ct.shape[1] < 2:
            continue
        rec = dict(variable=v, kind="categorical", n=len(q), n_UPR=int((q.donor_group_revised == "UPR").sum()), n_Reactive=int((q.donor_group_revised == "Reactive").sum()),
                   n_Other=int((q.donor_group_revised == "Other").sum()), table=ct.to_dict(), p_omnibus=stats.chi2_contingency(ct)[1])
        for k in ["UPR", "Reactive"]:
            a = pd.crosstab(q.donor_group_revised == k, q[v].astype(str))
            if a.shape == (2, 2):
                rec[f"p_{k}_vs_rest"] = stats.fisher_exact(a.values)[1]
        rows.append(rec)
    R = pd.DataFrame(rows)
    R["q_bh_omnibus"] = stats.false_discovery_control(R.p_omnibus)
    R.to_csv(OUT / "donor_level_group_tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 70)
    print(R.drop(columns=["table"]).round(3).to_string())
    print(R[["variable", "table"]].dropna().to_string())


if __name__ == "__main__":
    main()
