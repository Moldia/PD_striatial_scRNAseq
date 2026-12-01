"""Menon 2026: multicellular co-variation (astro vs micro, same donor x region), program separation (UPR vs Reactive within cell type)
and donor consistency across the four regions. Donor-mean module scores (results/30_menon2026/unit_scores.csv).
Null for co-variation: partial correlation controlling log mean counts of both cell types is not available per pair, so the
raw rho is compared with a null from 1000 donor permutations of one cell type within region (expect ~0) and with
the same statistic for 100 random matched gene sets is NOT computed here (module-level technical covariance not removed).
Output results/30_menon2026/multicellular.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
R = RESULTS / "30_menon2026"
u = pd.read_csv(R / "unit_scores.csv")
rows = []
W = u.pivot_table(index=["region", "donor"], columns="given_celltype", values=["score_upr", "score_reactive", "score_reactive_m22", "log_counts"])
W.columns = [f"{a}|{b}" for a, b in W.columns]; W = W.reset_index()
rng = np.random.default_rng(0)
def rho(a, b, d):
    q = d[[a, b]].dropna(); r, p = stats.spearmanr(q[a], q[b]); return r, p, len(q)
for reg, d in W.groupby("region"):
    for prog, ca, cm in [("UPR", "score_upr|Astrocytes", "score_upr|Microglia"), ("Reactive (astro m3, micro m5)", "score_reactive|Astrocytes", "score_reactive|Microglia"),
                         ("Reactive (astro m22, micro m5)", "score_reactive_m22|Astrocytes", "score_reactive|Microglia")]:
        r, p, n = rho(ca, cm, d); rows.append(dict(test="astro vs micro, same donor", region=reg, program=prog, n=n, rho=r, p=p))
    for ct in ["Astrocytes", "Microglia"]:
        a = "score_upr|" + ct; b = ("score_reactive_m22|" if ct == "Astrocytes" else "score_reactive|") + ct
        r, p, n = rho(a, b, d); rows.append(dict(test="UPR vs Reactive, same cell type", region=reg, program=ct, n=n, rho=r, p=p))
        b2 = "score_reactive|" + ct
        if ct == "Astrocytes":
            r, p, n = rho(a, b2, d); rows.append(dict(test="UPR vs Reactive (m3), same cell type", region=reg, program=ct, n=n, rho=r, p=p))
    # depth-adjusted astro-micro UPR (residualise on own log counts)
    for prog, ca, cm in [("UPR", "score_upr|Astrocytes", "score_upr|Microglia"), ("Reactive (m3/m5)", "score_reactive|Astrocytes", "score_reactive|Microglia")]:
        q = d[[ca, cm, "log_counts|Astrocytes", "log_counts|Microglia"]].dropna()
        ra = q[ca] - np.polyval(np.polyfit(q["log_counts|Astrocytes"], q[ca], 1), q["log_counts|Astrocytes"])
        rm = q[cm] - np.polyval(np.polyfit(q["log_counts|Microglia"], q[cm], 1), q["log_counts|Microglia"])
        r, p = stats.spearmanr(ra, rm); rows.append(dict(test="astro vs micro, depth-adjusted", region=reg, program=prog, n=len(q), rho=r, p=p))
# across-region donor consistency
for ct, cols in [("Astrocytes", {"UPR": "score_upr", "Reactive (m3)": "score_reactive", "Reactive (m22)": "score_reactive_m22"}), ("Microglia", {"UPR": "score_upr", "Reactive (m5)": "score_reactive"})]:
    for prog, col in cols.items():
        piv = u[u.given_celltype == ct].pivot_table(index="donor", columns="region", values=col)
        def mr(p):
            r = [stats.spearmanr(*p[[a, b]].dropna().values.T)[0] for i, a in enumerate(p.columns) for b in p.columns[i + 1:]]
            return np.mean(r)
        real = mr(piv); null = []
        for _ in range(500):
            pp = piv.copy()
            for c in pp.columns: pp[c] = rng.permutation(pp[c].values)
            null.append(mr(pp))
        rows.append(dict(test="donor consistency across 4 regions (mean pairwise rho)", region="all", program=f"{ct} {prog}", n=len(piv), rho=real, p=(1 + np.sum(np.array(null) >= real)) / 501))
out = pd.DataFrame(rows); out.to_csv(R / "multicellular.csv", index=False)
pd.set_option("display.width", 220, "display.max_rows", 200)
print(out.round(3).to_string())
