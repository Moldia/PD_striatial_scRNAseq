"""Redraw figures/03_classification/units_x_schemes_heatmap from the saved step-03 table (no recomputation), with the
vector heatmap of style.heatmap (same plot as in 03_donor_classification_robustness.py)."""
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, GROUP_COLORS, anon_unit
from style import apply_style, heatmap

apply_style()
LABELS = ["UPR", "Reactive", "Mixed", "Other", "Unclassified"]
FIG = FIGURES / "03_classification"
full = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
sch = [c for c in full.columns if c[:2] in ("S0", "S1", "S2", "S3", "S4", "S5", "S6", "S8") and full[c].dtype == object]
order = full.sort_values(["final_group", "Condition", "f_AR1"]).index
cmap = {k: i for i, k in enumerate(LABELS + ["Uncertain", "Borderline"])}
colors = [GROUP_COLORS.get(k, "#ffffff") if k not in ("Uncertain", "Borderline") else "#bdbdbd" for k in LABELS + ["Uncertain", "Borderline"]]
show = sch + ["final_group"]
mat = full.loc[order, show].astype(str).apply(lambda s: s.map(cmap)).astype(float).T.values
fig, ax = plt.subplots(figsize=(max(12, len(order) * 0.14), 0.4 * len(show) + 1.5))
heatmap(ax, mat, cmap=matplotlib.colors.ListedColormap(colors), vmin=0, vmax=len(colors) - 1)
ax.set_yticks(range(len(show)), show)
ax.set_xticks(range(len(order)), [f"{anon_unit(u)} ({full.loc[u, 'Condition'][0]})" for u in order], rotation=90, fontsize=5)
ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in colors], list(cmap), bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
plt.tight_layout()
plt.savefig(FIG / "units_x_schemes_heatmap.pdf"); plt.savefig(FIG / "units_x_schemes_heatmap.png", dpi=150)
print(sch, flush=True)
