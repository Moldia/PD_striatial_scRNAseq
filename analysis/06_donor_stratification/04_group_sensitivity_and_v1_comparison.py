"""Sensitivity analyses on the redefined snRNA donor groups + comparison with the v1 labels.

Inputs: results/03_classification/unit_classification_all_schemes.csv
Outputs (results/04_group_sensitivity/):
  sensitivity_claims.csv        PD enrichment / sex / group x condition after removing each flagged donor set
  donor_level_groups.csv        one row per donor: Putamen + Caudate final groups, donor summary label
  v1_vs_revised_labels.csv      donor-level v1 label (email 2026-06-12, "labels antiguas") vs revised units
  covariates_by_group.csv       Kruskal-Wallis / Fisher of donor covariates across revised groups (PD units)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, load_metadata, bh
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)

IN = RESULTS / "03_classification" / "unit_classification_all_schemes.csv"
OUT = RESULTS / "04_group_sensitivity"
OUT.mkdir(parents=True, exist_ok=True)
VALID = ["UPR", "Reactive", "Other"]

# v1 donor labels as distributed on 2026-06-12 (email to Gabriel / Juanma), regions pooled, old annotation
V1 = {raw('D5'): 'Other', raw('D8'): 'Other', raw('E3'): 'Reactive', raw('E4'): 'UPR', raw('F4'): 'Other', raw('E7'): 'Other',
      raw('E10'): 'Other', raw('E8'): 'UPR', raw('E6'): 'UPR', raw('E5'): 'Other', raw('A4'): 'Other', raw('C6'): 'Reactive',
      raw('C3'): 'Other', raw('D9'): 'Other', raw('A2'): 'Other', raw('B5'): 'Other', raw('A5'): 'Other', raw('A10'): 'Other',
      raw('A6'): 'Reactive', raw('B2'): 'Other', raw('B4'): 'UPR', raw('B10'): 'Other', raw('A7'): 'Other', raw('A9'): 'Other',
      raw('B1'): 'Other', raw('B3'): 'Other', raw('C8'): 'Reactive', raw('C5'): 'UPR', raw('C7'): 'Other', raw('C10'): 'Other',
      raw('A3'): 'Reactive', raw('A8'): 'Other', raw('C1'): 'Other', raw('B8'): 'UPR', raw('B9'): 'Reactive', raw('A1'): 'Reactive',
      raw('B7'): 'Other', raw('C2'): 'Other', raw('B6'): 'Reactive', raw('D2'): 'UPR', raw('D3'): 'Reactive', raw('D4'): 'Other',
      raw('D1'): 'Other', raw('D10'): 'Other', raw('F5'): 'Reactive', raw('D6'): 'UPR', raw('F2'): 'Other', raw('E1'): 'Other',
      raw('F6'): 'Other', raw('E2'): 'Reactive', raw('F3'): 'Other', raw('F1'): 'Other', raw('E9'): 'Other', raw('C4'): 'UPR',
      raw('C9'): None, raw('D7'): None}


def claims(d, col="final_group"):
    d = d[d[col].isin(VALID)]
    prog = d[col] != "Other"
    t = pd.crosstab(prog, d["Condition"]).reindex(index=[True, False], columns=["PD", "Control"]).fillna(0)
    or_, p = stats.fisher_exact(t.values)
    tab = pd.crosstab(d[col], d["Condition"])
    pchi = stats.chi2_contingency(tab)[1]
    dpd = d[d.Condition == "PD"]
    ts = pd.crosstab(dpd[col] == "UPR", dpd["sex"]).reindex(index=[True, False], columns=["M", "F"]).fillna(0)
    return dict(n_units=len(d), n_UPR=int((d[col] == "UPR").sum()), n_Reactive=int((d[col] == "Reactive").sum()),
                n_Other=int((d[col] == "Other").sum()), program_PD=int(t.loc[True, "PD"]),
                program_Ctrl=int(t.loc[True, "Control"]), OR_program_PD=or_, p_program=p, p_chi2=pchi,
                UPR_PD_M=int(ts.loc[True, "M"]), UPR_PD_F=int(ts.loc[True, "F"]), p_sex=stats.fisher_exact(ts.values)[1])


def main():
    u = pd.read_csv(IN, index_col=0)
    u["Subject"] = u["Subject"].astype(str)

    # sensitivity -----------------------------------------------------------------------------------------
    flags = ["flag_incidental_lbd_control", "flag_dbs_or_pallidotomy", "flag_infection_sepsis", "flag_age_lt60"]
    rows = [dict(analysis="all units", **claims(u))]
    for f in flags:
        rows.append(dict(analysis=f"exclude {f}", **claims(u[~u[f].astype(bool)])))
    rows.append(dict(analysis="exclude any flag", **claims(u[~u[flags].astype(bool).any(axis=1)])))
    rows.append(dict(analysis="Putamen only", **claims(u[u.Region == "Putamen"])))
    rows.append(dict(analysis="Caudate only", **claims(u[u.Region == "Caudate"])))
    # one unit per donor (non-independence check): keep the unit with more astrocytes
    one = u[u.final_group.isin(VALID)].sort_values("n_Astrocytes", ascending=False).drop_duplicates("Subject")
    rows.append(dict(analysis="one unit per donor (max astrocytes)", **claims(one)))
    sens = pd.DataFrame(rows)
    sens["p_program_bh"] = bh(sens.p_program)
    sens.to_csv(OUT / "sensitivity_claims.csv", index=False)

    # donor level -----------------------------------------------------------------------------------------
    piv = u.pivot_table(index="Subject", columns="Region", values="final_group", aggfunc="first")
    def summarise(r):
        v = [x for x in r.dropna() if x in VALID]
        if not v:
            return "Unclassified"
        if len(set(v)) == 1:
            return v[0]
        prog = [x for x in v if x != "Other"]
        return prog[0] if len(set(prog)) == 1 else "Discordant"
    piv["donor_group_revised"] = piv.apply(summarise, axis=1)
    piv["v1_label"] = piv.index.map(V1)
    meta = load_metadata()
    piv = piv.join(meta[["condition", "sex", "age", "origin"]])
    piv.to_csv(OUT / "donor_level_groups.csv")
    cmp_ = pd.crosstab(piv["v1_label"].fillna("NA"), piv["donor_group_revised"])
    cmp_.to_csv(OUT / "v1_vs_revised_labels.csv")
    changed = piv[(piv.v1_label.fillna("NA") != piv.donor_group_revised)]
    changed.to_csv(OUT / "v1_vs_revised_changed_donors.csv")

    # covariates by revised group (PD units, donor-level covariates) -----------------------------------------
    pdu = u[(u.Condition == "PD") & u.final_group.isin(VALID)].join(
        meta[["pmi_h", "lbd_braak", "thal", "nft_braak", "cerad", "cvd", "sn_pallor", "disease_duration",
              "age_onset", "apoe4_carrier"]], on="Subject")
    rows = []
    for c in ["age", "pmi_h", "lbd_braak", "thal", "nft_braak", "cerad", "sn_pallor", "disease_duration", "age_onset"]:
        grp = [x[c].dropna() for _, x in pdu.groupby("final_group")]
        p = stats.kruskal(*grp).pvalue if all(len(g) > 1 for g in grp) else np.nan
        rows.append(dict(covariate=c, test="Kruskal-Wallis", n=int(pdu[c].notna().sum()),
                         medians=pdu.groupby("final_group")[c].median().round(1).to_dict(), p=p))
    for c in ["cvd", "apoe4_carrier"]:
        x = pdu[[c, "final_group"]].dropna()
        t = pd.crosstab(x["final_group"], x[c])
        rows.append(dict(covariate=c, test="chi2", n=len(x), medians=t.to_dict(),
                         p=stats.chi2_contingency(t)[1] if t.shape[1] > 1 else np.nan))
    cv = pd.DataFrame(rows)
    cv["p_bh"] = bh(cv.p)
    cv.to_csv(OUT / "covariates_by_group.csv", index=False)

    pd.set_option("display.width", 250)
    print(sens.round(4).to_string())
    print(cmp_.to_string())
    print("changed donors:\n", changed[["Putamen", "Caudate", "donor_group_revised", "v1_label", "condition"]].to_string())
    print(cv.to_string())


if __name__ == "__main__":
    main()
