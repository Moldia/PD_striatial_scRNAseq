"""Fig C: PD vs control difference in state fractions by region, for the program-defining subpopulations (astrocytes AR1 / AR2, microglia MH-HSP / M1).
Annotated subpopulations in this study; classifier-transferred states in Fullard and Menon. Cohen d with 95% CI; * Mann-Whitney p < 0.05.
Outputs figures/34_integrated/Fig_C_state_fractions_by_region.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
R = pd.read_csv(RESULTS / "34_region_celltype" / "state_fractions_by_region.csv")
SH = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi", "prefrontal cortex": "PFC", "primary motor cortex": "M1 cortex", "primary visual cortex": "V1 cortex",
      "PUT": "Putamen", "SN": "Substantia nigra", "Putamen": "Putamen", "Caudate": "Caudate"}
ROWS = [("this study (annotated)", "Putamen"), ("this study (annotated)", "Caudate"), ("Menon 2026 (transferred)", "PUT"), ("Menon 2026 (transferred)", "SN"),
        ("Fullard 2024 (transferred)", "medial globus pallidus"), ("Fullard 2024 (transferred)", "primary motor cortex"), ("Fullard 2024 (transferred)", "prefrontal cortex"),
        ("Fullard 2024 (transferred)", "primary visual cortex"), ("Fullard 2024 (transferred)", "dorsal motor nucleus of vagus nerve")]
ROWS = [(d if d != "this study (annotated)" else "This study (annotated)", r) for d, r in ROWS]
R["dataset"] = R.dataset.replace({"this study (annotated)": "This study (annotated)"})
PAN = [("Astrocytes", "AR1", "AR1 astrocytes (UPR)", "#2b8a67"), ("Astrocytes", "AR2", "AR2 astrocytes (Reactive)", "#9c4a8f"),
       ("Microglia", "MH_HSP", "MH-HSP microglia (UPR)", "#2b8a67"), ("Microglia", "M1", "M1 microglia (Reactive)", "#9c4a8f")]
fig, axs = plt.subplots(1, 4, figsize=(8.2, 3.3), sharey=True, gridspec_kw=dict(wspace=0.08, left=0.235, right=0.99, top=0.88, bottom=0.17))
for ax, (ct, st, title, col) in zip(axs, PAN):
    ax.set_xlim(-1.3, 1.6); ax.set_ylim(len(ROWS) - 0.4, -0.6); ax.axvline(0, color=INK, lw=0.7)
    ax.set_title(title, fontsize=7.2, color=col, fontweight="bold", loc="left"); ax.set_xlabel("PD − control (d)", fontsize=6.5); ax.tick_params(axis="x", labelsize=6)
    for i, (ds, rg) in enumerate(ROWS):
        r = R[(R.dataset == ds) & (R.region == rg) & (R.celltype == ct) & (R.state == st)]
        if i in (2, 4): ax.axhline(i - 0.5, color=GRID, lw=0.8)
        if len(r):
            r = r.iloc[0]; ax.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [i, i], color=col, lw=1.1, alpha=0.85)
            ax.scatter([r.d], [i], s=22, color=col, marker="s", zorder=3, edgecolor="white", lw=0.4)
            if r.p < 0.05: ax.text(1.55, i, "*", ha="right", va="center", fontsize=8)
    ax.set_yticks([])
for i, (ds, rg) in enumerate(ROWS):
    axs[0].text(-1.36, i, f"{ds.split(' (')[0]} · {SH.get(rg, rg)}", ha="right", va="center", fontsize=6.6, clip_on=False)
fig.text(0.235, 0.015, "This study: annotated subpopulation fractions per donor and region. Fullard and Menon: states assigned by a classifier trained on our annotations (astrocyte accuracy 32–52%, microglia 74–78% on held-out cells).", fontsize=5.6, color=MUTED, wrap=True)
save_figure(fig, FIGURES / "34_integrated" / "Fig_C_state_fractions_by_region")
