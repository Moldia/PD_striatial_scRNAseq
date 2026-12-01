"""ED Fig. 7F (square version): group assigned to each snRNA-seq donor x region sample (columns) by each classification
scheme (rows) and the final consensus group, with condition and region strips on top.

Redrawn from the saved step-03 table (results/03_classification/unit_classification_all_schemes.csv; no recomputation),
replacing the wide figures/03_classification/units_x_schemes_heatmap. Labels follow the manuscript: Other -> Homeostatic,
UPR -> UPR-high. Columns ordered by final group (UPR-high, Reactive, Homeostatic, Borderline, Unclassified), then
condition (PD first), region and AR1 fraction. Sample names are omitted (107 columns in a square panel).
Colours: GROUP_COLORS / CONDITION_COLORS (style.py), regions as scripts 48/49b/52 (Caudate #8fb3d9, Putamen #2f5f8f).
Output: figures/03_classification/F69_units_x_schemes_square.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, heatmap, GROUP_COLORS, CONDITION_COLORS

apply_style(font__size=6, axes__labelsize=6, xtick__labelsize=6, ytick__labelsize=6)
REGION_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}
MM = 1 / 25.4

full = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
SCHEMES = ["S0_original", "S1_grid_modal", "S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial", "S5_scores_astro",
           "S5b_scores_astro_m22", "S5c_scores_micro", "S6_multicellular", "S8_bootstrap"]
ROW_LABEL = {s: s.replace("_", " ", 1).replace("_", " ") for s in SCHEMES}
ROW_LABEL.update({"S5b_scores_astro_m22": "S5b scores astro (m22)", "S3a_ctrl90": "S3a control 90th pct",
                  "S3b_gmm": "S3b GMM", "S4_binomial": "S4 binomial", "final_group": "Final group"})

DISPLAY = {"UPR": "UPR-high", "Reactive": "Reactive", "Other": "Homeostatic", "Mixed": "Mixed",
           "Uncertain": "Uncertain", "Borderline": "Borderline", "Unclassified": "Unclassified"}
CATS = ["UPR-high", "Reactive", "Homeostatic", "Mixed", "Uncertain", "Borderline", "Unclassified"]
CAT_COL = {"UPR-high": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"], "Homeostatic": GROUP_COLORS["Other"],
           "Mixed": GROUP_COLORS["Mixed"], "Uncertain": "#bdbdbd", "Borderline": GROUP_COLORS["Borderline"],
           "Unclassified": "#ececec"}

# column order
go = {g: i for i, g in enumerate(["UPR", "Reactive", "Other", "Borderline", "Unclassified"])}
full["_g"] = full.final_group.map(go)
full["_c"] = full.Condition.map({"PD": 0, "Control": 1})
full["_r"] = full.Region.map({"Putamen": 0, "Caudate": 1})
order = full.sort_values(["_g", "_c", "_r", "f_AR1"], ascending=[True, True, True, False]).index
d = full.loc[order]

rows = SCHEMES + ["final_group"]
lab = d[rows].astype(str).apply(lambda s: s.map(DISPLAY))
unknown = set(np.unique(lab.values.astype(str))) - set(CATS)
assert not unknown - {"nan"}, unknown
M = lab.apply(lambda s: s.map({c: i for i, c in enumerate(CATS)})).T.values.astype(float)

# figure: square, ~ 90 x 90 mm
fig = plt.figure(figsize=(90 * MM, 90 * MM))
L, R, W = 0.27, 0.98, None
ax_c = fig.add_axes([L, 0.955, R - L, 0.035])
ax_r = fig.add_axes([L, 0.915, R - L, 0.035])
ax = fig.add_axes([L, 0.33, R - L, 0.575])
n = len(d)

for a, col, cmapd, name in [(ax_c, "Condition", CONDITION_COLORS, "Condition"), (ax_r, "Region", REGION_COLORS, "Region")]:
    keys = list(cmapd)
    heatmap(a, d[col].map({k: i for i, k in enumerate(keys)}).values[None, :].astype(float),
            cmap=ListedColormap([cmapd[k] for k in keys]), vmin=0, vmax=len(keys) - 1)
    a.set_xticks([]); a.set_yticks([0], [name])
    a.tick_params(length=0)
    for s in a.spines.values():
        s.set_visible(False)

heatmap(ax, M, cmap=ListedColormap([CAT_COL[c] for c in CATS]), vmin=0, vmax=len(CATS) - 1)
ax.set_yticks(range(len(rows)), [ROW_LABEL[r] for r in rows])
ax.get_yticklabels()[-1].set_fontweight("bold")
ax.tick_params(length=0)
ax.set_xticks([])
ax.axhline(len(rows) - 1.5, color="white", lw=1.2)
for s in ax.spines.values():
    s.set_visible(False)

# separators and group names at block boundaries
fg = d.final_group.map(DISPLAY).values
bounds = [0] + [i for i in range(1, n) if fg[i] != fg[i - 1]] + [n]
for b in bounds[1:-1]:
    for a in (ax, ax_c, ax_r):
        a.axvline(b - 0.5, color="white", lw=0.8)
for b0, b1 in zip(bounds[:-1], bounds[1:]):
    name = fg[b0]
    short = {"UPR-high": "UPR-high", "Reactive": "Reactive", "Homeostatic": "Homeostatic",
             "Borderline": "B", "Unclassified": "U"}[name]
    ax.text((b0 + b1 - 1) / 2, len(rows) - 0.5 + 0.35, f"{short}\n(n = {b1 - b0})" if b1 - b0 > 8 else short,
            ha="center", va="top", fontsize=5.5)
fig.text(0.03, 0.235, "B, Borderline; U, unclassified (< 30 astrocytes)", ha="left", va="top", fontsize=5)

# legends
h1 = [Patch(color=CAT_COL[c], label=c) for c in CATS]
h2 = [Patch(color=CONDITION_COLORS[k], label=k) for k in CONDITION_COLORS]
h3 = [Patch(color=REGION_COLORS[k], label=k) for k in REGION_COLORS]
kw = dict(frameon=False, fontsize=5.5, handlelength=1, handleheight=0.8, borderaxespad=0, columnspacing=0.8,
          handletextpad=0.4, title_fontsize=6)
fig.legend(handles=h1, title="Group", loc="upper left", bbox_to_anchor=(0.03, 0.2), ncol=3, alignment="left", **kw)
fig.legend(handles=h2, title="Condition", loc="upper left", bbox_to_anchor=(0.63, 0.2), ncol=1, alignment="left", **kw)
fig.legend(handles=h3, title="Region", loc="upper left", bbox_to_anchor=(0.80, 0.2), ncol=1, alignment="left", **kw)

out = FIGURES / "03_classification" / "F69_units_x_schemes_square"
save_figure(fig, out, bbox_inches=None)
print("saved", out, "| units", n, "| final", d.final_group.value_counts().to_dict(), flush=True)
