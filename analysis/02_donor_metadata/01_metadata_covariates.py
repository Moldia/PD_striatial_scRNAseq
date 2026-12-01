"""Block A — donor metadata table + covariate analyses (R1.1-R1.4, R1.10, R1.18, R3 stats, R1 minor 2/3).

Outputs (revision/results/01_metadata/):
  extended_data_table1_donors.csv      one row per donor, anonymised IDs, all harmonised covariates + flags
  age_summary.csv / age_tests.csv      recomputed age statistics (Comment R1.2)
  coverage_by_condition.csv            n available per covariate (report n for every test)
  condition_vs_covariates.csv          PD vs control for each covariate (MWU / Fisher), BH-adjusted
Donor-group tests are run later (script 03) once groups are redefined.
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import load_metadata, load_cell_obs, RESULTS, bh
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)

OUT = RESULTS / "01_metadata"
OUT.mkdir(parents=True, exist_ok=True)

NUMERIC = ["age", "pmi_h", "lbd_braak", "thal", "nft_braak", "cerad", "sn_pallor", "brain_weight",
           "age_onset", "disease_duration", "lb_density"]
BINARY = ["cvd", "apoe4_carrier", "flag_incidental_lbd_control", "flag_dbs_or_pallidotomy",
          "flag_infection_sepsis", "flag_age_lt60"]


def main():
    m = load_metadata()
    obs = load_cell_obs()
    regions = obs.groupby("Subject")["Region"].apply(lambda s: ",".join(sorted(s.unique())))
    m["regions_snrna"] = regions.reindex(m.index)

    # anonymised IDs: reuse the manuscript mapping (0_patient_stratification.ipynb, cell 15)
    anon = {raw('A1'): 'A1', raw('A2'): 'A2', raw('A3'): 'A3', raw('A4'): 'A4', raw('A5'): 'A5', raw('A6'): 'A6', raw('A7'): 'A7',
            raw('A8'): 'A8', raw('A9'): 'A9', raw('A10'): 'A10', raw('B1'): 'B1', raw('B2'): 'B2', raw('B3'): 'B3', raw('B4'): 'B4',
            raw('B5'): 'B5', raw('B6'): 'B6', raw('B7'): 'B7', raw('B8'): 'B8', raw('B9'): 'B9', raw('B10'): 'B10', raw('C1'): 'C1',
            raw('C2'): 'C2', raw('C3'): 'C3', raw('C4'): 'C4', raw('C5'): 'C5', raw('C6'): 'C6', raw('C7'): 'C7', raw('C8'): 'C8',
            raw('C9'): 'C9', raw('C10'): 'C10', raw('D1'): 'D1', raw('D2'): 'D2', raw('D3'): 'D3', raw('D4'): 'D4', raw('D5'): 'D5',
            raw('D6'): 'D6', raw('D7'): 'D7', raw('D8'): 'D8', raw('D9'): 'D9', raw('D10'): 'D10', raw('E1'): 'E1',
            raw('E2'): 'E2', raw('E3'): 'E3', raw('E4'): 'E4', raw('E5'): 'E5', raw('E6'): 'E6', raw('E7'): 'E7',
            raw('E8'): 'E8', raw('E9'): 'E9', raw('E10'): 'E10', raw('F1'): 'F1', raw('F2'): 'F2', raw('F3'): 'F3',
            raw('F4'): 'F4', raw('F5'): 'F5', raw('F6'): 'F6'}
    m["donor_id_anon"] = m.index.map(anon)

    cols = (["donor_id_anon", "condition", "origin", "age", "age_censored_90", "sex", "pmi_h", "regions_snrna",
             "lbd_braak", "consensus_lb", "thal", "nft_braak", "cerad", "NIA-AA overall", "cvd", "APOE",
             "sn_pallor", "age_onset", "disease_duration", "lb_density", "genetic_data_available",
             "GBA1_carrier", "LRRK2_G2019S_carrier", "SNCA_variant"]
            + [c for c in m.columns if c.startswith("flag_")])
    m[cols].sort_values(["condition", "donor_id_anon"]).to_csv(OUT / "extended_data_table1_donors.csv")

    # coverage
    cov = pd.DataFrame({c: m.groupby("condition")[c].apply(lambda s: s.notna().sum()) for c in NUMERIC + BINARY}).T
    cov["total"] = cov.sum(axis=1)
    cov.to_csv(OUT / "coverage_by_condition.csv")

    # age (R1.2)
    rows = []
    for g, x in m.groupby("condition"):
        a = x["age"]
        rows.append(dict(condition=g, n=len(a), mean=a.mean(), sd=a.std(), median=a.median(), min=a.min(),
                         max=a.max(), n_censored_90plus=int(x["age_censored_90"].sum() + (a >= 90).sum()
                                                            - (x["age_censored_90"] & (a >= 90)).sum()),
                         n_lt60=int((a < 60).sum())))
    pd.DataFrame(rows).to_csv(OUT / "age_summary.csv", index=False)
    pdv, ctv = m.loc[m.condition == "PD", "age"], m.loc[m.condition == "Control", "age"]
    tests = [
        ("MWU all donors (90+ coded 90)", stats.mannwhitneyu(pdv, ctv).pvalue, f"PD med {pdv.median()} vs Ctrl med {ctv.median()}"),
        ("MWU controls >=60 only", stats.mannwhitneyu(pdv, ctv[ctv >= 60]).pvalue, f"Ctrl>=60 med {ctv[ctv >= 60].median()}"),
        ("Fisher >=90 vs <90", stats.fisher_exact(pd.crosstab(m.condition, m.age >= 90).values)[1],
         f"PD {(pdv >= 90).sum()}/{len(pdv)} vs Ctrl {(ctv >= 90).sum()}/{len(ctv)}"),
    ]
    pd.DataFrame(tests, columns=["test", "p", "note"]).to_csv(OUT / "age_tests.csv", index=False)

    # PD vs control for each covariate
    rows = []
    for c in NUMERIC:
        a, b = m.loc[m.condition == "PD", c].dropna(), m.loc[m.condition == "Control", c].dropna()
        p = stats.mannwhitneyu(a, b).pvalue if len(a) > 2 and len(b) > 2 else np.nan
        rows.append(dict(covariate=c, test="MWU", n_pd=len(a), n_ctrl=len(b), pd_median=a.median(),
                         ctrl_median=b.median(), p=p))
    for c in BINARY + ["sex"]:
        x = m[[c, "condition"]].dropna()
        x = x[x[c] != "nan"]
        t = pd.crosstab(x[c], x["condition"])
        p = stats.fisher_exact(t.values)[1] if t.shape == (2, 2) else np.nan
        rows.append(dict(covariate=c, test="Fisher", n_pd=int((x.condition == "PD").sum()),
                         n_ctrl=int((x.condition == "Control").sum()), table=t.to_dict(), p=p))
    res = pd.DataFrame(rows)
    res["p_bh"] = bh(res["p"])
    res.to_csv(OUT / "condition_vs_covariates.csv", index=False)

    flags = m[[c for c in m.columns if c.startswith("flag_")]].sum().to_dict()
    print("donors:", len(m), m.condition.value_counts().to_dict())
    print("flags:", flags)
    print(res[["covariate", "test", "n_pd", "n_ctrl", "p", "p_bh"]].to_string())
    print(pd.read_csv(OUT / "age_tests.csv").to_string())


if __name__ == "__main__":
    main()
