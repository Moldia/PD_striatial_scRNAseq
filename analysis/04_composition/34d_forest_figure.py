"""Fig B: PD vs control effect (Cohen d, donor level) by brain region class, separately for astrocytes and microglia and for the UPR and Reactive programs.
Rows: dataset x region class (square size ~ 1/SE^2) and the random-effects pooled estimate of each class (diamond).
Outputs figures/34_integrated/Fig_B_region_celltype_forest.pdf|png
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
E_ = pd.read_csv(RESULTS / "34_region_celltype" / "dataset_class_effects.csv"); P = pd.read_csv(RESULTS / "34_region_celltype" / "pooled_by_class.csv")
CLS = ["Striatum", "Substantia nigra / midbrain", "Cortex", "Globus pallidus", "Brainstem (DMNX)"]
PAN = [("Astrocytes", "UPR", "Astrocytes · UPR (m1)", "#2b8a67"), ("Astrocytes", "Reactive (m22)", "Astrocytes · Reactive (m22)", "#9c4a8f"),
       ("Microglia", "UPR", "Microglia · UPR (m9)", "#2b8a67"), ("Microglia", "Reactive (m5)", "Microglia · Reactive (m5)", "#9c4a8f")]
ORDER = ["This study", "Menon 2026", "Xu 2023", "Smajić 2022", "Kamath 2022", "Wang 2024", "Martirosyan 2024", "Menon 2026", "Zhu 2024", "Fullard 2024"]
rows = []   # (kind, class, label, key)
y = 0
for c in CLS:
    sub = E_[E_["class"] == c]
    if sub.empty: continue
    rows.append(("head", c, c, y)); y += 1
    names = sorted(sub.name.unique(), key=lambda n: (ORDER.index(n) if n in ORDER else 99))
    for n in names:
        reg = sub[sub.name == n].regions.iloc[0].replace("dorsal motor nucleus of vagus nerve", "DMNX").replace("medial globus pallidus", "GPi").replace("primary motor cortex", "M1").replace("primary visual cortex", "V1").replace("prefrontal cortex", "PFC")
        rows.append(("study", c, f"{n}  ({reg})", n)); y += 1
    rows.append(("pool", c, "pooled (random effects)", c)); y += 1
H = y
fig, axs = plt.subplots(1, 4, figsize=(8.2, 0.19 * H + 1.2), sharey=True, gridspec_kw=dict(wspace=0.08, left=0.255, right=0.99, top=0.9, bottom=0.12))
for ax, (ct, prog, title, col) in zip(axs, PAN):
    ax.set_ylim(H - 0.3, -0.7); ax.set_xlim(-1.4, 2.6); ax.axvline(0, color=INK, lw=0.7)
    ax.set_title(title, fontsize=7.2, color=col, fontweight="bold", loc="left")
    ax.set_xlabel("PD − control (d)", fontsize=6.5); ax.tick_params(axis="x", labelsize=6)
    for kind, c, label, key in rows:
        yy = [r[3] if r[0] == "head" else None for r in rows]
    yi = 0
    for kind, c, label, key in rows:
        if kind == "head":
            ax.axhspan(yi - 0.5, yi + 0.5, color=GRID, alpha=0.55, lw=0, zorder=0)
        elif kind == "study":
            r = E_[(E_.name == key) & (E_["class"] == c) & (E_.celltype == ct) & (E_.program == prog)]
            if len(r):
                r = r.iloc[0]; ax.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [yi, yi], color=col, lw=1, alpha=0.8, zorder=2)
                ax.scatter([r.d], [yi], s=max(8, min(60, 3.0 / r.se ** 2)), color=col, marker="s", zorder=3, edgecolor="white", lw=0.4)
                if r.p_mwu < 0.05: ax.text(2.55, yi, "*", ha="right", va="center", fontsize=8, color=INK)
        else:
            r = P[(P["class"] == key) & (P.celltype == ct) & (P.program == prog)]
            if len(r):
                r = r.iloc[0]
                ax.fill([r.lo, r.d, r.hi, r.d], [yi, yi - 0.28, yi, yi + 0.28], color=INK, zorder=4)
        yi += 1
    if ax is axs[0]:
        yi = 0
        for kind, c, label, key in rows:
            ax.text(-1.45, yi, label, ha="right", va="center", fontsize=6.6 if kind != "head" else 7, fontweight="bold" if kind in ("head", "pool") else "normal",
                    color=INK if kind != "study" else INK, clip_on=False)
            yi += 1
    ax.set_yticks([])
fig.text(0.255, 0.012, "squares: dataset-level effect (95% CI); * Mann–Whitney p < 0.05; diamonds: random-effects pool per region class", fontsize=6, color=MUTED)
save_figure(fig, FIGURES / "34_integrated" / "Fig_B_region_celltype_forest")
