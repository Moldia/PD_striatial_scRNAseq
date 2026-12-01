"""Do alternative reactivity gene sets track PD in the external datasets?
For every gene set (35a/35b), cell type and dataset: donor-level PD vs control effect (Cohen d), averaging the donor's units over the regions with both groups
(Kamath: nigra only; Menon: four regions; Fullard: five regions). External pool = random-effects meta-analysis over the eight external datasets.
In our cohort we also compute (i) the PD effect and (ii) the Reactive-vs-Other and UPR-vs-Other effects at unit level (final consensus groups, script 03),
which says how strongly each set marks the Reactive group there. Also: within each external dataset, Spearman correlation of every set with the primary
Reactive score (astrocyte m22, microglia m5) across units.
Outputs results/35_alt_reactivity/{geneset_effects, geneset_pooled, geneset_vs_primary}.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
OUT = RESULTS / "35_alt_reactivity"
NAME = {"this_study_striatum": "This study", "fullard2024_multiregion": "Fullard", "menon2026": "Menon", "xu2023_putamen": "Xu", "kamath2022_sn": "Kamath",
        "smajic2022_midbrain": "Smajić", "wang2024_sn": "Wang", "martirosyan2024_sn": "Martirosyan", "zhu2024_pfc": "Zhu"}
def d_se(a, b):
    n1, n2 = len(a), len(b); sd = np.sqrt(((n1 - 1) * a.var() + (n2 - 1) * b.var()) / (n1 + n2 - 2)); d = (a.mean() - b.mean()) / sd
    return d, np.sqrt(1 / n1 + 1 / n2 + d ** 2 / (2 * (n1 + n2)))
cls = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)["final_group"]
rows, prim = [], []
PRIM = {"Astrocytes": "Hotspot m22", "Microglia": "Hotspot m5"}
for ds in NAME:
    f = OUT / f"{ds}__geneset_unit_scores.csv"
    if not f.exists(): print("missing", ds); continue
    u = pd.read_csv(f); u["donor"] = u.unit.str.split("|").str[0]
    for (ct, gs), g in u.groupby(["celltype", "geneset"]):
        reg_ok = [r for r, h in g.groupby("region") if (h.condition == "PD").sum() >= 3 and (h.condition == "Control").sum() >= 3]
        h = g[g.region.isin(reg_ok)]
        dd = h.groupby("donor").agg(s=("score_z", "mean"), c=("condition", "first")).reset_index()
        a, b = dd.loc[dd.c == "PD", "s"], dd.loc[dd.c == "Control", "s"]
        if len(a) < 4 or len(b) < 4: continue
        d, se = d_se(a, b)
        r = dict(dataset=ds, name=NAME[ds], celltype=ct, geneset=gs, family=g.family.iloc[0], n_pd=len(a), n_ctrl=len(b), d=d, se=se, p=stats.mannwhitneyu(a, b).pvalue,
                 tail=float((a > b.quantile(0.9)).mean()))
        if ds == "this_study_striatum":
            gu = g.copy(); gu["grp"] = gu.unit.str.replace("|", "_", regex=False).map(cls)
            for grp in ["Reactive", "UPR"]:
                x, y = gu.loc[gu.grp == grp, "score_z"], gu.loc[gu.grp == "Other", "score_z"]
                if len(x) > 3 and len(y) > 3:
                    dg, seg = d_se(x, y); r[f"d_{grp}_vs_Other"] = dg; r[f"p_{grp}_vs_Other"] = stats.mannwhitneyu(x, y).pvalue
        rows.append(r)
    # correlation with the primary Reactive score across units
    W = u.pivot_table(index=["celltype", "unit"], columns="geneset", values="score_z")
    for ct, pr in PRIM.items():
        if ct in W.index.get_level_values(0) and pr in W.columns:
            X = W.loc[ct]
            for gs in X.columns:
                if gs != pr and X[gs].notna().sum() > 8: prim.append(dict(dataset=ds, celltype=ct, geneset=gs, rho_with_primary=stats.spearmanr(X[gs], X[pr], nan_policy="omit")[0]))
E_ = pd.DataFrame(rows); E_.to_csv(OUT / "geneset_effects.csv", index=False)
pd.DataFrame(prim).to_csv(OUT / "geneset_vs_primary.csv", index=False)
def re(d, se):
    w = 1 / se ** 2; fe = (w * d).sum() / w.sum(); Q = (w * (d - fe) ** 2).sum(); k = len(d)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0
    w2 = 1 / (se ** 2 + tau2); m = (w2 * d).sum() / w2.sum(); s = np.sqrt(1 / w2.sum()); return m, s, k
pool = []
ext = E_[E_.dataset != "this_study_striatum"]
mine = E_[E_.dataset == "this_study_striatum"].set_index(["celltype", "geneset"])
for (ct, gs), g in ext.groupby(["celltype", "geneset"]):
    m, s, k = re(g.d.values, g.se.values)
    r = dict(celltype=ct, geneset=gs, family=g.family.iloc[0], k=k, d_ext=m, lo=m - 1.96 * s, hi=m + 1.96 * s, p_ext=2 * (1 - stats.norm.cdf(abs(m / s))),
             n_pos=int((g.d > 0).sum()))
    if (ct, gs) in mine.index:
        q = mine.loc[(ct, gs)]
        for c in ["d", "p", "d_Reactive_vs_Other", "d_UPR_vs_Other", "p_Reactive_vs_Other", "p_UPR_vs_Other"]:
            r[f"ours_{c}"] = q.get(c, np.nan)
    pool.append(r)
P = pd.DataFrame(pool); P.to_csv(OUT / "geneset_pooled.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 400, "display.max_columns", 30)
for ct in ["Astrocytes", "Microglia"]:
    q = P[P.celltype == ct].sort_values("ours_d_Reactive_vs_Other", ascending=False)
    print("=====", ct); print(q[["geneset", "family", "ours_d_Reactive_vs_Other", "ours_d", "d_ext", "lo", "hi", "p_ext", "n_pos", "k"]].round(2).to_string(index=False))
