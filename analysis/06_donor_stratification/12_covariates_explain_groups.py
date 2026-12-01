"""Do demographic, pathological or technical covariates explain the donor groups / programme levels?
(R1.2, R1.3, R1.4, R1.10, R1.18, R3 P22; reviewers' central concern.)

Unit = donor x region (n=107; classified n=96). Five complementary analyses:
 A. Univariate association of every covariate with group (all units and PD-only): Kruskal-Wallis / chi2,
    effect sizes (epsilon^2 / Cramer's V), BH.
 B. Variance partitioning of the continuous programme readouts (logit AR1 / AR2 fraction, astro and microglia
    UPR / Reactive unit-mean scores): OLS with all core covariates, drop-one partial R^2 per covariate, plus a
    linear mixed model with a donor random intercept for inference (units from one donor are not independent).
 C. Prediction: can covariates alone predict group membership? Penalised logistic regression, donor-grouped
    5-fold CV repeated 20x, AUC vs a label-permutation null (200 perms). Feature sets: demographics, pathology
    (with missing indicators), technical/QC, all; compared with PD status alone.
 D. Covariate-adjusted PD enrichment: GEE logistic (programme ~ PD + covariates), donor clusters, exchangeable.
 E. Technical/QC: nuclei numbers and per-cell complexity of astrocytes/microglia by group.
Outputs results/12_covariates/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, CELL_SCORES, load_metadata, bh

OUT = RESULTS / "12_covariates"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)
GROUPS = ["Other", "UPR", "Reactive"]


def build_table():
    u = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    meta = load_metadata()
    cov = ["age", "sex", "pmi_h", "origin", "lbd_braak", "thal", "nft_braak", "cerad", "cvd", "apoe4_carrier",
           "sn_pallor", "disease_duration", "age_onset", "brain_weight", "flag_dbs_or_pallidotomy",
           "flag_infection_sepsis", "flag_incidental_lbd_control"]
    u = u.drop(columns=[c for c in cov if c in u.columns]).join(meta[cov], on="Subject")
    cs = pd.read_parquet(CELL_SCORES)
    for ct, short in [("Astrocytes", "astro"), ("Microglia", "micro")]:
        c = cs[cs.population == ct].groupby("unit")
        u[f"{short}_median_genes"] = c["n_genes"].median()
        u[f"{short}_median_umis"] = c["n_counts"].median()
        u[f"{short}_score_upr"] = c["score_upr"].mean()
        u[f"{short}_score_reactive"] = c["score_reactive"].mean()
    tot_cols = [c for c in u.columns if c.startswith("n_") and c[2:3].isupper()]
    u["n_glia_total"] = u[tot_cols].sum(axis=1)
    u["log_n_astro"] = np.log10(u["n_Astrocytes"] + 1)
    u["log_n_glia"] = np.log10(u["n_glia_total"] + 1)
    eps = 1e-3
    u["logit_AR1"] = np.log((u.f_AR1 + eps) / (1 - u.f_AR1 + eps))
    u["logit_AR2"] = np.log((u.f_AR2 + eps) / (1 - u.f_AR2 + eps))
    u["is_PD"] = (u.Condition == "PD").astype(int)
    u["male"] = (u.sex == "M").astype(int)
    u["putamen"] = (u.Region == "Putamen").astype(int)
    u["pmi_imp"] = u.pmi_h.fillna(u.pmi_h.median())
    for f in ["flag_dbs_or_pallidotomy", "flag_infection_sepsis", "flag_incidental_lbd_control"]:
        u[f] = u[f].astype(float)
    return u


NUM = {"demographic": ["age", "pmi_h"], "pathology": ["lbd_braak", "thal", "nft_braak", "cerad", "sn_pallor",
                                                       "disease_duration", "age_onset", "brain_weight"],
       "technical": ["log_n_astro", "log_n_glia", "astro_median_genes", "astro_median_umis",
                     "micro_median_genes", "micro_median_umis"]}
CAT = {"demographic": ["sex", "origin", "Region"], "pathology": ["cvd", "apoe4_carrier",
                                                                   "flag_incidental_lbd_control"],
       "clinical events": ["flag_dbs_or_pallidotomy", "flag_infection_sepsis"]}


# ---------------------------------------------------------------- A univariate
def univariate(u):
    rows = []
    for subset, d in [("all units", u), ("PD units", u[u.Condition == "PD"])]:
        d = d[d.final_group.isin(GROUPS)]
        for fam, vars_ in NUM.items():
            for v in vars_:
                g = [d.loc[d.final_group == k, v].dropna() for k in GROUPS]
                n = sum(len(x) for x in g)
                if min(len(x) for x in g) < 2:
                    continue
                h, p = stats.kruskal(*g)
                eps2 = (h - len(g) + 1) / (n - len(g))
                rows.append(dict(subset=subset, family=fam, covariate=v, test="Kruskal-Wallis", n=n,
                                 effect=max(eps2, 0), effect_name="epsilon^2", p=p,
                                 summary={k: round(float(x.median()), 2) for k, x in zip(GROUPS, g)}))
        for fam, vars_ in CAT.items():
            for v in vars_:
                x = d[[v, "final_group"]].dropna()
                t = pd.crosstab(x[v], x["final_group"])
                if t.shape[0] < 2:
                    continue
                chi2, p, _, _ = stats.chi2_contingency(t)
                cv = np.sqrt(chi2 / (t.values.sum() * (min(t.shape) - 1)))
                rows.append(dict(subset=subset, family=fam, covariate=v, test="chi2", n=int(t.values.sum()),
                                 effect=cv, effect_name="Cramer V", p=p, summary=t.to_dict()))
    r = pd.DataFrame(rows)
    r["q_bh"] = r.groupby("subset")["p"].transform(lambda p: bh(p.values))
    r.to_csv(OUT / "A_univariate_covariate_vs_group.csv", index=False)
    return r


# ---------------------------------------------------------------- B variance partitioning
def variance_partition(u):
    outcomes = ["logit_AR1", "logit_AR2", "astro_score_upr", "astro_score_reactive",
                "micro_score_upr", "micro_score_reactive"]
    terms = {"condition (PD)": "is_PD", "age": "age", "sex": "C(sex)", "PMI": "pmi_imp", "brain bank": "C(origin)",
             "region": "C(Region)", "n astrocytes (log)": "log_n_astro", "astro complexity": "astro_median_genes"}
    rows, mm = [], []
    d0 = u[u.n_Astrocytes >= 30].copy()
    for y in outcomes:
        d = d0.dropna(subset=[y, "astro_median_genes"])
        full = " + ".join(terms.values())
        f = smf.ols(f"{y} ~ {full}", d).fit()
        rows.append(dict(outcome=y, term="TOTAL (all covariates)", partial_R2=f.rsquared, n=len(d), p=f.f_pvalue))
        for name, t in terms.items():
            red = smf.ols(f"{y} ~ " + " + ".join(v for v in terms.values() if v != t), d).fit()
            pr2 = (red.ssr - f.ssr) / red.ssr
            ft = f.compare_f_test(red)
            rows.append(dict(outcome=y, term=name, partial_R2=pr2, n=len(d), p=ft[1]))
        # mixed model (donor random intercept)
        try:
            lm = smf.mixedlm(f"{y} ~ {full}", d, groups=d["Subject"]).fit(reml=True)
            for k, v in lm.params.items():
                if k in ("Intercept", "Group Var"):
                    continue
                mm.append(dict(outcome=y, coef=k, estimate=v, p=lm.pvalues.get(k, np.nan)))
            mm.append(dict(outcome=y, coef="donor variance share",
                           estimate=float(lm.cov_re.iloc[0, 0] / (lm.cov_re.iloc[0, 0] + lm.scale)), p=np.nan))
        except Exception as e:
            mm.append(dict(outcome=y, coef="FAILED", estimate=np.nan, p=np.nan, note=repr(e)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "B_variance_partition_partialR2.csv", index=False)
    pd.DataFrame(mm).to_csv(OUT / "B_mixed_model_coefficients.csv", index=False)
    return r


# ---------------------------------------------------------------- C prediction
def design(d, family):
    X = pd.DataFrame(index=d.index)
    nums = {"demographic": ["age", "pmi_imp"], "pathology": NUM["pathology"] + ["cvd", "apoe4_carrier"],
            "technical": NUM["technical"]}
    if family == "all":
        cols = nums["demographic"] + nums["pathology"] + nums["technical"]
    elif family == "PD status only":
        X["is_PD"] = d.is_PD
        return X
    else:
        cols = nums[family]
    for c in cols:
        x = d[c].astype(float)
        if x.isna().any():
            X[c + "_missing"] = x.isna().astype(int)
        X[c] = x.fillna(x.median())
    if family in ("demographic", "all"):
        X["male"] = d.male; X["putamen"] = d.putamen
        X = X.join(pd.get_dummies(d.origin, prefix="bank", drop_first=True).astype(int))
    return X


def cv_auc(X, y, groups, reps=20, seed=0):
    aucs = []
    for r in range(reps):
        rng = np.random.default_rng(seed + r)
        ug = np.unique(groups); perm = dict(zip(ug, rng.permutation(len(ug))))
        g = np.array([perm[x] for x in groups])
        pred = np.zeros(len(y))
        for tr, te in GroupKFold(5).split(X, y, g):
            if len(np.unique(y[tr])) < 2:
                pred[te] = y[tr].mean(); continue
            m = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=2000, class_weight="balanced"))
            m.fit(X.iloc[tr], y[tr]); pred[te] = m.predict_proba(X.iloc[te])[:, 1]
        aucs.append(roc_auc_score(y, pred))
    return float(np.mean(aucs))


def prediction(u):
    d = u[u.final_group.isin(GROUPS)].copy()
    d = d.dropna(subset=["astro_median_genes", "micro_median_genes"])
    rows = []
    for target, yv in [("UPR vs rest", d.final_group == "UPR"), ("Reactive vs rest", d.final_group == "Reactive"),
                       ("programme vs Other", d.final_group != "Other")]:
        y = yv.astype(int).values
        for fam in ["PD status only", "demographic", "pathology", "technical", "all"]:
            X = design(d, fam)
            auc = cv_auc(X, y, d.Subject.values, reps=20)
            null = [cv_auc(X, RNG.permutation(y), d.Subject.values, reps=1, seed=100 + i) for i in range(200)]
            rows.append(dict(target=target, features=fam, n_features=X.shape[1], n=len(y), n_pos=int(y.sum()),
                             cv_AUC=auc, null_mean=np.mean(null), null_q95=np.quantile(null, 0.95),
                             p_perm=(1 + np.sum(np.array(null) >= auc)) / 201))
            print(rows[-1], flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "C_covariate_prediction_auc.csv", index=False)
    return r


# ---------------------------------------------------------------- D adjusted PD enrichment
def adjusted_enrichment(u):
    d = u[u.final_group.isin(GROUPS)].copy()
    d["programme"] = (d.final_group != "Other").astype(int)
    d["is_UPR"] = (d.final_group == "UPR").astype(int); d["is_Reactive"] = (d.final_group == "Reactive").astype(int)
    rows = []
    models = {"unadjusted": "is_PD", "+ age, sex": "is_PD + age + C(sex)",
              "+ age, sex, PMI, bank, region": "is_PD + age + C(sex) + pmi_imp + C(origin) + C(Region)",
              "+ ... + nuclei QC": "is_PD + age + C(sex) + pmi_imp + C(origin) + C(Region) + log_n_astro + astro_median_genes"}
    for out in ["programme", "is_UPR", "is_Reactive"]:
        for name, f in models.items():
            dd = d.dropna(subset=["astro_median_genes"])
            try:
                m = smf.gee(f"{out} ~ {f}", "Subject", dd, family=sm.families.Binomial(),
                            cov_struct=sm.cov_struct.Exchangeable()).fit()
                b, se = m.params["is_PD"], m.bse["is_PD"]
                rows.append(dict(outcome=out, model=name, OR=np.exp(b), lo=np.exp(b - 1.96 * se),
                                 hi=np.exp(b + 1.96 * se), p=m.pvalues["is_PD"], n=len(dd)))
            except Exception as e:
                rows.append(dict(outcome=out, model=name, note=repr(e)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "D_adjusted_pd_enrichment_gee.csv", index=False)
    return r


# ---------------------------------------------------------------- E technical / QC
def technical(u):
    d = u[u.final_group.isin(GROUPS)]
    rows = []
    for v in ["n_Astrocytes", "n_Microglia", "n_glia_total", "astro_median_genes", "astro_median_umis",
              "micro_median_genes", "micro_median_umis"]:
        g = [d.loc[d.final_group == k, v].dropna() for k in GROUPS]
        rows.append(dict(variable=v, **{f"median_{k}": float(x.median()) for k, x in zip(GROUPS, g)},
                         p_kruskal=stats.kruskal(*g).pvalue))
    r = pd.DataFrame(rows); r["q_bh"] = bh(r.p_kruskal)
    r.to_csv(OUT / "E_technical_qc_by_group.csv", index=False)
    return r


if __name__ == "__main__":
    u = build_table()
    u.to_csv(OUT / "unit_table_with_covariates.csv")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(univariate(u).sort_values("p").head(20).round(4).to_string())
    print(variance_partition(u).round(4).to_string())
    print(adjusted_enrichment(u).round(4).to_string())
    print(technical(u).round(4).to_string())
    print(prediction(u).round(3).to_string())
