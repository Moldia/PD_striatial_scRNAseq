"""Response Figure 27: Menon 2026 (Banner cohort) - PD vs control and AD-type co-pathology vs UPR / Reactive programmes.
A. PD minus control (donor-mean module score, in control SD units) per region x programme; * = age/sex/PMI/counts-adjusted p < 0.05.
B. Within PD, Spearman rho of donor-mean scores vs amyloid plaque total, Thal phase, tangle total, Braak NFT stage, dementia (putamen, SN).
C. Putamen microglia UPR and Reactive scores by donor group.
Outputs figures/30_menon2026/Response_Figure_27_menon2026.pdf|png (copied to figures/response_figures)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID, CONDITION_COLORS, CMAP_DIV

apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
R = RESULTS / "30_menon2026"
u = pd.read_csv(R / "unit_scores.csv"); A = pd.read_csv(R / "test_A.csv"); B = pd.read_csv(R / "test_B.csv")
ROWS = [("Astrocytes", "score_upr", "Astro UPR (m1)"), ("Astrocytes", "score_reactive", "Astro Reactive (m3)"),
        ("Astrocytes", "score_reactive_m22", "Astro Reactive (m22)"), ("Microglia", "score_upr", "Micro UPR (m9)"),
        ("Microglia", "score_reactive", "Micro Reactive (m5)")]
REG = [("PUT", "Putamen"), ("SN", "Subst. nigra"), ("CING", "Cingulate"), ("MTG", "Mid. temporal")]
fig = plt.figure(figsize=(8.8, 3.7))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.35, 0.95], wspace=0.45)

# A
ax = fig.add_subplot(gs[0]); Z = np.zeros((len(ROWS), len(REG))); S = np.empty(Z.shape, dtype=object)
for i, (ct, sc_, _) in enumerate(ROWS):
    for j, (rg, _) in enumerate(REG):
        d = u[(u.region == rg) & (u.given_celltype == ct)]
        sd = d.loc[d.pd == 0, sc_].std()
        Z[i, j] = (d.loc[d.pd == 1, sc_].mean() - d.loc[d.pd == 0, sc_].mean()) / sd
        r = A[(A.region == rg) & (A.celltype == ct) & (A.score == sc_)]
        S[i, j] = "*" if len(r) and r.p_adj.iloc[0] < 0.05 else ""
im = ax.imshow(Z, cmap=CMAP_DIV, vmin=-1.5, vmax=1.5, aspect="auto")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        ax.text(j, i, f"{Z[i, j]:+.2f}{S[i, j]}", ha="center", va="center", fontsize=6, color=INK)
ax.set_xticks(range(len(REG))); ax.set_xticklabels([r[1] for r in REG], rotation=40, ha="right")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([r[2] for r in ROWS]); ax.set_title("A  PD minus control (control SD)", loc="left", fontsize=7)
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.ax.tick_params(labelsize=6)

# B
ax = fig.add_subplot(gs[1])
VARS = [("plaque_total", "Plaque total"), ("thal", "Thal phase"), ("tangle_total", "Tangle total"), ("braak_nft", "Braak NFT"), ("dementia", "Dementia")]
cols = [(rg, v, vl) for rg in ["PUT", "SN"] for v, vl in VARS]
Z = np.full((len(ROWS), len(cols)), np.nan); S = np.empty(Z.shape, dtype=object)
for i, (ct, sc_, _) in enumerate(ROWS):
    for j, (rg, v, _) in enumerate(cols):
        r = B[(B.region == rg) & (B.celltype == ct) & (B.score == sc_) & (B.variable == v)]
        if len(r):
            Z[i, j] = r.rho.iloc[0]; S[i, j] = "*" if r.p.iloc[0] < 0.05 else ""
im = ax.imshow(Z, cmap=CMAP_DIV, vmin=-0.6, vmax=0.6, aspect="auto")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        if not np.isnan(Z[i, j]):
            ax.text(j, i, f"{Z[i, j]:+.2f}{S[i, j]}", ha="center", va="center", fontsize=5.2, color=INK)
ax.axvline(len(VARS) - 0.5, color="white", lw=2)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[2] for c in cols], rotation=50, ha="right", fontsize=6)
ax.set_yticks([])
ax.text(len(VARS) / 2 - 0.5, -0.75, "Putamen", ha="center", fontsize=7, color=INK); ax.text(len(VARS) * 1.5 - 0.5, -0.75, "Substantia nigra", ha="center", fontsize=7, color=INK)
ax.set_title("B  Within PD: Spearman ρ", loc="left", fontsize=7, pad=24)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.ax.tick_params(labelsize=6)

# C
ax = fig.add_subplot(gs[2])
d = u[(u.region == "PUT") & (u.given_celltype == "Microglia")].copy()
d["grp"] = np.where(d.pd == 0, "Control", np.where(d.ad_dx == 1, "PD + AD", np.where(d.amyloid_pos == 0, "PD, no plaques", np.where(d.amyloid_pos == 1, "PD, plaques", "PD, n/a"))))
order = ["Control", "PD, no plaques", "PD, plaques", "PD + AD"]
rng = np.random.default_rng(0)
for k, (sc_, off, col) in enumerate([("score_reactive", -0.18, "#ae54a0"), ("score_upr", 0.18, "#429d78")]):
    for x, g in enumerate(order):
        v = d.loc[d.grp == g, sc_]
        if len(v):
            ax.scatter(x + off + rng.normal(0, 0.04, len(v)), v, s=7, color=col, alpha=0.7, lw=0)
            ax.hlines(v.median(), x + off - 0.14, x + off + 0.14, color=INK, lw=1)
ax.set_xticks(range(len(order))); ax.set_xticklabels([f"{g} (n={int((d.grp == g).sum())})" for g in order], fontsize=6, rotation=35, ha="right")
ax.set_ylabel("Putamen microglia, donor-mean score"); ax.set_title("C  Putamen microglia", loc="left", fontsize=7)
ax.scatter([], [], color="#ae54a0", s=8, label="Reactive (m5)"); ax.scatter([], [], color="#429d78", s=8, label="UPR (m9)"); ax.legend(frameon=False, fontsize=6, loc="upper right")
out = FIGURES / "30_menon2026"; save_figure(fig, out / "Response_Figure_27_menon2026")
print(d.grp.value_counts().to_dict())
