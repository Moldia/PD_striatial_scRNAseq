"""Same donor-level score-vs-amyloid tests in our striatum cohort (results/20_amyloid/donor_amyloid.csv) and in Menon 2026
(results/30_menon2026/test_B.csv), so that the two can be put side by side; BH over the Menon within-PD family.
Output: results/30_menon2026/compare_own_vs_menon.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

OUT = RESULTS / "30_menon2026"
o = pd.read_csv(RESULTS / "20_amyloid" / "donor_amyloid.csv")
rows = []
pdo = o[o.condition == "PD"]
for s in ["astro_UPR_score", "astro_Reactive_score", "micro_UPR_score", "micro_Reactive_score"]:
    for v in ["thal", "cerad", "nft_braak"]:
        q = pdo.dropna(subset=[s, v])
        if len(q) >= 8:
            r, p = stats.spearmanr(q[v], q[s]); rows.append(dict(cohort="this study (donor mean, PD)", score=s, variable=v, n=len(q), rho=r, p=p))
    q = pdo.dropna(subset=[s, "amyloid"])
    a, b = q.loc[q.amyloid > 0, s], q.loc[q.amyloid == 0, s]
    rows.append(dict(cohort="this study (donor mean, PD)", score=s, variable="amyloid-positive minus negative", n=len(q), rho=a.mean() - b.mean(),
                     p=stats.mannwhitneyu(a, b).pvalue, n_pos=len(a), n_neg=len(b)))
    c = o[o.condition != "PD"].dropna(subset=[s]); d = pdo.dropna(subset=[s])
    rows.append(dict(cohort="this study", score=s, variable="PD minus control", n=len(c) + len(d), rho=d[s].mean() - c[s].mean(),
                     p=stats.mannwhitneyu(d[s], c[s]).pvalue, n_pos=len(d), n_neg=len(c)))
B = pd.read_csv(OUT / "test_B.csv")
from statsmodels.stats.multitest import multipletests
B["q_BH"] = multipletests(B.p, method="fdr_bh")[1]
B.to_csv(OUT / "test_B.csv", index=False)
res = pd.DataFrame(rows); res.to_csv(OUT / "compare_own_vs_menon.csv", index=False)
pd.set_option("display.width", 220, "display.max_columns", 20)
print(res.round(3).to_string())
print(B[B.p < 0.1].round(3).to_string())
print("Menon test_B family size:", len(B), " q<0.05:", int((B.q_BH < 0.05).sum()))
