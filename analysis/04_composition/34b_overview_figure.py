"""Overview figure: the nine cohorts (this study + eight external), brain regions, donors by group, nuclei, and the metadata each provides.
Outputs figures/34_integrated/Fig_A_cohort_overview.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
# name, region text, region class, donors {ctrl, pd, pdd(dementia/LBD), ad}, total nuclei, scored astro+micro, metadata flags (0/0.5/1)
META = ["Age", "Sex", "PMI", "Lewy body\nstage", "Amyloid\n(Thal/plaque)", "CERAD /\nBraak NFT", "Dementia /\nsubtype"]
D = [
 ("This study (2026)", "Putamen, caudate", "striatum", dict(ctrl=20, pd=36), 266769, 65458, [1, 1, 1, 1, 0.5, 0.5, 0.5]),
 ("Xu 2023", "Putamen", "striatum", dict(ctrl=4, pd=4, ad=4), 38929, 7558, [0, 0, 0, 0, 0, 0, 0.5]),
 ("Menon 2026", "Putamen, nigra, cingulate, MTG, cerebellum", "multi", dict(ctrl=21, pd=80), 4502568, 652404, [1, 1, 1, 1, 1, 1, 1]),
 ("Fullard 2024", "DMNX, GPi, M1, PFC, V1", "multi", dict(ctrl=24, pd=73), 2096155, 172983, [1, 1, 1, 1, 0, 0, 0]),
 ("Smajić 2022", "Midbrain", "nigra", dict(ctrl=6, pd=5), 41436, 8611, [0, 0, 0, 0, 0, 0, 0]),
 ("Kamath 2022", "Substantia nigra (caudate: controls only)", "nigra", dict(ctrl=12, pd=6, pdd=4), 434340, 65304, [1, 1, 1, 0, 0, 0, 1]),
 ("Wang 2024", "Substantia nigra", "nigra", dict(ctrl=8, pd=6, pdd=16), 457453, 21294, [1, 1, 1, 0.5, 0, 0.5, 1]),
 ("Martirosyan 2024", "Substantia nigra", "nigra", dict(ctrl=14, pd=15), 83484, 33705, [1, 1, 1, 1, 0, 0.5, 0]),
 ("Zhu 2024", "Prefrontal cortex", "cortex", dict(ctrl=6, pd=6), 77983, 14018, [0, 0, 0, 0, 0, 0, 0]),
]
COL = dict(ctrl="#1ec167", pd="#ffd652", pdd="#e8903a", ad="#8e6bbf")
LAB = dict(ctrl="control", pd="PD", pdd="PD with dementia / LBD", ad="Alzheimer's disease")
n = len(D)
fig = plt.figure(figsize=(8.4, 0.43 * n + 1.9))
gs = fig.add_gridspec(1, 4, width_ratios=[1.5, 1.25, 1.3, 1.55], wspace=0.08, left=0.015, right=0.985, top=1 - 0.35 / (0.43 * n + 1.9), bottom=0.25)
axs = [fig.add_subplot(gs[0, i]) for i in range(4)]
for ax in axs:
    ax.set_ylim(n - 0.5, -0.5); ax.set_yticks([])
    for sp_ in ["left", "bottom"]: ax.spines[sp_].set_visible(False)
# 1 names / regions
ax = axs[0]; ax.set_xlim(0, 1); ax.set_xticks([]); ax.set_title("Cohort", loc="left", fontsize=7.5, color=MUTED)
for i, (nm, reg, cl, dn, tot, sc, md) in enumerate(D):
    ax.text(0.0, i - 0.12, nm, va="center", fontsize=7.5, fontweight="bold", color=INK)
    ax.text(0.0, i + 0.2, reg, va="center", fontsize=6.2, color=MUTED)
    if i % 2 == 0: ax.axhspan(i - 0.5, i + 0.5, color=GRID, alpha=0.35, zorder=0, lw=0)
for ax in axs[1:]:
    for i in range(0, n, 2): ax.axhspan(i - 0.5, i + 0.5, color=GRID, alpha=0.35, zorder=0, lw=0)
# 2 donors
ax = axs[1]; ax.set_xlim(0, 110); ax.set_title("Donors", loc="left", fontsize=7.5, color=MUTED); ax.set_xticks([0, 50, 100])
for i, (nm, reg, cl, dn, tot, sc, md) in enumerate(D):
    x = 0
    for k in ["ctrl", "pd", "pdd", "ad"]:
        if k in dn:
            ax.barh(i, dn[k], left=x, height=0.55, color=COL[k], edgecolor="white", lw=0.5)
            if dn[k] >= 6: ax.text(x + dn[k] / 2, i, str(dn[k]), ha="center", va="center", fontsize=6, color=INK)
            x += dn[k]
    ax.text(x + 2, i, str(x), va="center", fontsize=6.6, color=MUTED)
# 3 nuclei (log)
ax = axs[2]; ax.set_xscale("log"); ax.set_xlim(2e3, 2e7); ax.set_title("Nuclei (log scale)", loc="left", fontsize=7.5, color=MUTED)
ax.set_xticks([1e4, 1e5, 1e6, 1e7]); ax.set_xticklabels(["10k", "100k", "1M", "10M"])
for i, (nm, reg, cl, dn, tot, sc, md) in enumerate(D):
    ax.plot([sc, tot], [i, i], color=MUTED, lw=1, zorder=1)
    ax.scatter([tot], [i], s=22, facecolor="white", edgecolor=INK, lw=1, zorder=2)
    ax.scatter([sc], [i], s=22, color="#2b6f9e", zorder=3)
ax.scatter([], [], s=22, facecolor="white", edgecolor=INK, label="all nuclei"); ax.scatter([], [], s=22, color="#2b6f9e", label="astrocytes + microglia scored")
ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=1, handletextpad=0.2)
# 4 metadata
ax = axs[3]; ax.set_xlim(-0.5, len(META) - 0.5); ax.set_title("Metadata recorded", loc="left", fontsize=7.5, color=MUTED)
ax.set_xticks(range(len(META))); ax.set_xticklabels([m.replace("\n", " ") for m in META], fontsize=6, rotation=40, ha="right", rotation_mode="anchor"); ax.xaxis.tick_bottom(); ax.tick_params(length=0, pad=2)
ax.set_title("Metadata recorded", loc="left", fontsize=7.5, color=MUTED)
for i, (nm, reg, cl, dn, tot, sc, md) in enumerate(D):
    for j, v in enumerate(md):
        ax.scatter(j, i, s=30, facecolor=("#2b6f9e" if v == 1 else "white"), edgecolor=("#2b6f9e" if v > 0 else GRID), lw=1.2)
        if v == 0.5: ax.scatter(j, i, s=5, color="#2b6f9e")
for k, v in COL.items(): fig.patches.append(Rectangle((0, 0), 0, 0, color=v, label=LAB[k]))
h = [Rectangle((0, 0), 1, 1, color=COL[k]) for k in COL]
fig.legend(h, [LAB[k] for k in COL], loc="lower left", bbox_to_anchor=(0.02, 0.0), ncol=4, frameon=False, fontsize=6, handlelength=1, columnspacing=1.0)
fig.text(0.985, 0.012, "metadata: filled = available, ring with dot = partial, empty = none", ha="right", fontsize=5.8, color=MUTED)
save_figure(fig, FIGURES / "34_integrated" / "Fig_A_cohort_overview")
