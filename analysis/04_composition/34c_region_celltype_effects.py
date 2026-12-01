"""Does the PD association of each program depend on brain region and on cell type?
Input: results/16_module_consistency/*__unit_scores.csv (module z per donor x region unit, same pseudobulk method for every dataset).
Step 1  For each dataset and region class (striatum, substantia nigra / midbrain, cortex, globus pallidus, brainstem): donor-level score = mean over the
        regions of the class; PD vs control effect size d (Cohen) with SE and Mann-Whitney p. One row per dataset x class keeps entries independent.
Step 2  Random-effects (DerSimonian-Laird) pooled d per class, cell type and program; heterogeneity between classes (Q_between) and striatum vs rest.
Step 3  Within the three multi-region cohorts (this study, Fullard, Menon): PD x region interaction (OLS, donor-clustered SE, Wald test).
Outputs results/34_region_celltype/{dataset_class_effects,pooled_by_class,interaction_tests}.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
IN = RESULTS / "16_module_consistency"; OUT = RESULTS / "34_region_celltype"; OUT.mkdir(parents=True, exist_ok=True)
NAME = {"this_study_striatum": "This study", "fullard2024_multiregion": "Fullard 2024", "xu2023_putamen": "Xu 2023", "kamath2022_sn": "Kamath 2022",
        "smajic2022_midbrain": "Smajić 2022", "wang2024_sn": "Wang 2024", "martirosyan2024_sn": "Martirosyan 2024", "zhu2024_pfc": "Zhu 2024", "menon2026": "Menon 2026"}
def cls(ds, reg):
    r = str(reg).lower()
    if ds in ("this_study_striatum", "xu2023_putamen") or r in ("put", "putamen"): return "Striatum"
    if r in ("sn", "midbrain") or "nigra" in r: return "Substantia nigra / midbrain"
    if r in ("cing", "mtg") or "cortex" in r: return "Cortex"
    if "pallidus" in r: return "Globus pallidus"
    if "vagus" in r: return "Brainstem (DMNX)"
    return None
PROG = {("Astrocytes", "UPR (m1)"): ("Astrocytes", "UPR"), ("Astrocytes", "Reactive alt (m22)"): ("Astrocytes", "Reactive (m22)"), ("Astrocytes", "Reactive (m3)"): ("Astrocytes", "Reactive (m3)"),
        ("Microglia", "UPR (m9)"): ("Microglia", "UPR"), ("Microglia", "Reactive (m5)"): ("Microglia", "Reactive (m5)")}
def d_se(a, b):
    n1, n2 = len(a), len(b); sd = np.sqrt(((n1 - 1) * a.var() + (n2 - 1) * b.var()) / (n1 + n2 - 2)); d = (a.mean() - b.mean()) / sd
    return d, np.sqrt(1 / n1 + 1 / n2 + d ** 2 / (2 * (n1 + n2)))
rows, inter = [], []
for f in sorted(IN.glob("*__unit_scores.csv")):
    ds = f.name.split("__")[0]; u = pd.read_csv(f)
    u["donor"] = u.unit.str.split("|").str[0]; u["class"] = [cls(ds, r) for r in u.region]
    for (ct, mod), (ct2, prog) in PROG.items():
        x = u[(u.celltype == ct) & (u.module == mod) & u["class"].notna()]
        if x.empty: continue
        for c, g in x.groupby("class"):
            dd = g.groupby("donor").agg(s=("score_z", "mean"), cond=("condition", "first")).reset_index()
            a, b = dd.loc[dd.cond == "PD", "s"], dd.loc[dd.cond == "Control", "s"]
            if len(a) < 4 or len(b) < 4: continue
            d, se = d_se(a, b)
            rows.append(dict(dataset=ds, name=NAME[ds], regions=", ".join(sorted(g.region.astype(str).unique())), **{"class": c}, celltype=ct, program=prog, n_pd=len(a), n_ctrl=len(b), d=d, se=se,
                             p_mwu=stats.mannwhitneyu(a, b).pvalue, frac_pd_above_ctrl_p90=float((a > b.quantile(0.9)).mean())))
        if ds in ("this_study_striatum", "fullard2024_multiregion", "menon2026") and x.region.nunique() > 2 or ds == "this_study_striatum":
            y = x.copy(); y["pd"] = (y.condition == "PD").astype(int)
            y = y[y.region.isin(y.groupby("region").condition.nunique().loc[lambda v: v > 1].index)]
            if y.region.nunique() > 1:
                m0 = smf.ols("score_z ~ pd + C(region)", y).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(y.donor)[0]})
                m1 = smf.ols("score_z ~ pd * C(region)", y).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(y.donor)[0]})
                names = [n for n in m1.params.index if n.startswith("pd:")]
                w = m1.wald_test(" , ".join(f"{n} = 0" for n in names), scalar=True)
                inter.append(dict(dataset=NAME[ds], celltype=ct, program=prog, n_regions=y.region.nunique(), wald_chi2=float(w.statistic), df=len(names), p_interaction=float(w.pvalue)))
E_ = pd.DataFrame(rows); E_.to_csv(OUT / "dataset_class_effects.csv", index=False)
pd.DataFrame(inter).to_csv(OUT / "interaction_tests.csv", index=False)
def re(d, se):
    w = 1 / se ** 2; fe = (w * d).sum() / w.sum(); Q = (w * (d - fe) ** 2).sum(); k = len(d)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0
    w2 = 1 / (se ** 2 + tau2); m = (w2 * d).sum() / w2.sum(); s = np.sqrt(1 / w2.sum())
    return m, s, Q, k, tau2
pooled = []
for (ct, prog), g in E_.groupby(["celltype", "program"]):
    for c, h in g.groupby("class"):
        m, s, Q, k, t2 = re(h.d.values, h.se.values)
        pooled.append(dict(celltype=ct, program=prog, **{"class": c}, k=k, n_pd=int(h.n_pd.sum()), n_ctrl=int(h.n_ctrl.sum()), d=m, se=s, lo=m - 1.96 * s, hi=m + 1.96 * s,
                           p=2 * (1 - stats.norm.cdf(abs(m / s))), I2=(100 * max(0, (Q - (k - 1)) / Q) if k > 1 and Q > 0 else 0)))
    P = pd.DataFrame([r for r in pooled if r["celltype"] == ct and r["program"] == prog])
    if len(P) > 1:
        w = 1 / P.se ** 2; fe = (w * P.d).sum() / w.sum(); Qb = (w * (P.d - fe) ** 2).sum()
        for r in pooled:
            if r["celltype"] == ct and r["program"] == prog: r["p_between_classes"] = 1 - stats.chi2.cdf(Qb, len(P) - 1)
        st = P[P["class"] == "Striatum"]; ot = P[P["class"] != "Striatum"]
        if len(st) and len(ot):
            wo = 1 / ot.se ** 2; mo = (wo * ot.d).sum() / wo.sum(); so = np.sqrt(1 / wo.sum()); z = (st.d.iloc[0] - mo) / np.sqrt(st.se.iloc[0] ** 2 + so ** 2)
            for r in pooled:
                if r["celltype"] == ct and r["program"] == prog: r["p_striatum_vs_rest"] = 2 * (1 - stats.norm.cdf(abs(z))); r["diff_striatum_minus_rest"] = st.d.iloc[0] - mo
pd.DataFrame(pooled).to_csv(OUT / "pooled_by_class.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 300, "display.max_columns", 30)
print(pd.DataFrame(pooled).round(3).to_string(index=False)); print(pd.DataFrame(inter).round(3).to_string(index=False))
