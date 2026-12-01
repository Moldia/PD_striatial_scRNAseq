"""46. Do the UPR and Reactive glial programs track clinical severity? Menon et al. 2026 PD donors (R2, clinical meaning of the donor groups).

Our cohort has no motor or cognitive scores, the Menon cohort (Banner Sun Health Research Institute) does: last MMSE, motor UPDRS (off and on
medication), disease duration (years since neurological diagnosis), age at diagnosis, dementia (yes/no) and years with dementia.
Donor-level mean UPR / Reactive module scores (30b; same modules as in this study) of astrocytes and microglia in putamen, substantia nigra,
cingulate and temporal cortex are correlated (Spearman) with each variable within the 80 PD donors; every test is also run as an OLS model
adjusted for age at death, sex, PMI and log mean counts (standardised score ~ standardised variable + covariates).
Sensitivity: MMSE restricted to tests <= 24 months before death, UPDRS to <= 24 months before death.
Multiple testing: BH across all tests (variable x region x cell type x score) and within the putamen.
Outputs results/46_menon_clinical/clinical_tests.csv, clinical_summary.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

IN = RESULTS / "30_menon2026"
OUT = RESULTS / "46_menon_clinical"; OUT.mkdir(parents=True, exist_ok=True)
SC = ["score_upr", "score_reactive"]
VARS = {"mmse": "last MMSE", "updrs_off": "motor UPDRS (off)", "updrs_on": "motor UPDRS (on)", "dx_years": "disease duration (years)",
        "dx_age": "age at diagnosis", "dementia": "dementia (yes/no)", "dementia_years": "years with dementia"}


def main():
    m = pd.read_csv(IN / "donor_metadata.csv").rename(columns={"BannerID": "donor"})
    n = lambda c: pd.to_numeric(m[c], errors="coerce")
    meta = pd.DataFrame({"donor": m.donor, "pd": (m.PD == "yes").astype(int), "mmse": n("last_mmse_test_score"), "mmse_gap": n("last_mmse_interval_before_death"),
                         "updrs_off": n("motor_updrs_score_off"), "updrs_on": n("motor_updrs_score_on"), "updrs_gap": n("motor_updrs_score_months_prior_to_death"),
                         "dx_years": n("neurological_dx_years"), "dx_age": n("neurological_dx_age"), "dementia": n("dementia_yn"),
                         "dementia_years": n("dementia_years")})
    meta["mmse_recent"] = meta.mmse.where(meta.mmse_gap <= 24)
    meta["updrs_off_recent"] = meta.updrs_off.where(meta.updrs_gap <= 24)
    u = pd.read_csv(IN / "unit_scores.csv")
    u = u[(u.pd == 1)].drop(columns=["dementia"]).merge(meta.drop(columns="pd"), on="donor", how="left")
    u["z_age"] = u.age; u["z_pmi"] = u.pmi
    rows = []
    for (reg, ct), d in u.groupby(["region", "given_celltype"]):
        for s in SC:
            for v in ["mmse", "mmse_recent", "updrs_off", "updrs_off_recent", "updrs_on", "dx_years", "dx_age", "dementia", "dementia_years"]:
                q = d.dropna(subset=[v, s])
                if len(q) < 8 or q[v].nunique() < 2:
                    continue
                r, p = stats.spearmanr(q[v], q[s])
                qq = q.dropna(subset=["age", "pmi"]).copy()
                qq["x"] = (qq[v] - qq[v].mean()) / qq[v].std(); qq["y"] = (qq[s] - qq[s].mean()) / qq[s].std()
                f = smf.ols("y ~ x + age + female + pmi + log_counts", qq).fit()
                rows.append(dict(region=reg, celltype=ct, score=s, variable=v, n=len(q), rho=r, p=p, beta_adj=f.params["x"], p_adj=f.pvalues["x"]))
    R = pd.DataFrame(rows)
    main_ = R[~R.variable.isin(["mmse_recent", "updrs_off_recent"])].copy()
    main_["q_bh_all"] = stats.false_discovery_control(main_.p)
    main_["q_bh_putamen"] = np.nan
    pu = main_.region == "PUT"
    main_.loc[pu, "q_bh_putamen"] = stats.false_discovery_control(main_.loc[pu, "p"])
    R = R.merge(main_[["region", "celltype", "score", "variable", "q_bh_all", "q_bh_putamen"]], how="left", on=["region", "celltype", "score", "variable"])
    R.to_csv(OUT / "clinical_tests.csv", index=False)
    S = (main_.assign(sig=main_.p < 0.05).groupby("variable").agg(n_tests=("p", "size"), n_p05=("sig", "sum"), min_p=("p", "min"), min_q_all=("q_bh_all", "min"),
                                                                  max_abs_rho=("rho", lambda x: x.abs().max())).round(3))
    S.to_csv(OUT / "clinical_summary.csv")
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(S)
    print("n PD donors with variable:", {k: int(meta.loc[meta.pd == 1, k].notna().sum()) for k in ["mmse", "mmse_recent", "updrs_off", "updrs_off_recent", "updrs_on", "dx_years", "dx_age", "dementia", "dementia_years"]})
    print(R[(R.region == "PUT")].round(3).sort_values("p").head(20).to_string())
    print(R.round(3).sort_values("p").head(12).to_string())


if __name__ == "__main__":
    main()
