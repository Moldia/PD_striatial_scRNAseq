"""R2.2 — dot plots of UPR-related genes for Response Figure 22 (2026-10-22; replaces the z-score heatmap F13 and the
astrocyte/microglia-only dot plots of step 09).

(A) every glial subpopulation (astrocytes, microglia, OPCs, oligodendrocytes), grouped by cell type;
(B) every cell population of the glia/non-neuronal object.
Genes: UPR sensors, HSPA5 (BiP), transcriptional targets of the ATF6, IRE1/XBP1 and PERK/ATF4 branches, heat shock genes
(same panel as 09). Dot size = fraction of nuclei with >= 1 count; colour = mean log-normalised expression scaled 0-1 per gene
across the rows of the panel. Transcript levels do not measure branch activation (post-translational).
Inputs: results/09_upr_branch/{mean,pct}_expr_by_{subpopulations,population}.csv, n_cells_by_*.csv
Outputs: figures/09_upr_branch/F41_upr_dotplot_subpopulations.pdf|png, F41_upr_dotplot_populations.pdf|png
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
from style import apply_style, save_figure, POPULATION_COLORS, INK, MUTED, CMAP_SEQ
apply_style()

IN = RESULTS / "09_upr_branch"
FIG = FIGURES / "09_upr_branch"
GENES = {
    "Sensors": ["ERN1", "EIF2AK3", "ATF6"],
    "BiP": ["HSPA5"],
    "ATF6 targets": ["HSP90B1", "CALR", "PDIA4", "PDIA6", "MANF", "HYOU1", "SEL1L"],
    "IRE1α/XBP1 targets": ["XBP1", "DNAJB9", "SEC61A1", "EDEM1"],
    "PERK/ATF4 targets": ["ATF4", "DDIT3", "PPP1R15A", "ASNS", "TRIB3"],
    "Heat shock": ["HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "BAG3", "HSPB1", "CRYAB"],
}
SUBPOPS = {
    "Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"],
    "Microglia": ["MH", "MH_HSP", "DAM", "M1"],
    "OPCs": ["OPCs-A", "OPCs-C", "OPCs-D", "PDAOPCs", "COPs"],
    "Oligodendrocytes": ["immOL-A", "immOL-B", "immOL-C", "MOL-A", "MOL-B", "MOL-F", "MOL-G", "PDAO-1", "PDAO-2", "PDAO-3"],
}
POPULATIONS = ["Astrocytes", "Microglia", "PM", "OPCs", "Oligodendrocytes", "EpCs", "Vascular", "Fibroblasts", "Lymphocytes"]
LABEL = {"MH_HSP": "MH-HSP", "PM": "Perivascular macrophages", "EpCs": "Ependymal cells", "OPCs": "OPCs"}


def dotplot(key, rows, blocks, stem, title):
    mean = pd.read_csv(IN / f"mean_expr_by_{key}.csv", index_col=0)
    pct = pd.read_csv(IN / f"pct_expr_by_{key}.csv", index_col=0)
    n = pd.read_csv(IN / f"n_cells_by_{key}.csv", index_col=0)["n_cells"]
    genes = [g for gs in GENES.values() for g in gs]
    M, P = mean.loc[rows, genes].values, pct.loc[rows, genes].values
    Z = (M - M.min(axis=0)) / np.maximum(M.max(axis=0) - M.min(axis=0), 1e-9)
    nr, nc = len(rows), len(genes)
    fig, ax = plt.subplots(figsize=(0.24 * nc + 3.2, 0.24 * nr + 1.6))
    xx, yy = np.meshgrid(np.arange(nc), np.arange(nr))
    sca = ax.scatter(xx.ravel(), yy.ravel(), s=P.ravel() * 95 + 1, c=Z.ravel(), cmap=CMAP_SEQ, vmin=0, vmax=1,
                     edgecolors=INK, linewidths=0.25)
    ax.set_xticks(range(nc)); ax.set_xticklabels(genes, rotation=90, fontstyle="italic", fontsize=7)
    ax.set_yticks(range(nr))
    ax.set_yticklabels([f"{LABEL.get(r, r)}  (n = {n[r]:,})" for r in rows], fontsize=7)
    ax.set_xlim(-1.45, nc - 0.4); ax.set_ylim(nr - 0.5, -0.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    # gene blocks: brackets on top, dashed separators
    x0 = 0
    for name, gs in GENES.items():
        x1 = x0 + len(gs) - 1
        ax.plot([x0 - 0.3, x1 + 0.3], [-0.95, -0.95], color=INK, lw=0.7, clip_on=False)
        ax.text((x0 + x1) / 2, -1.15, name, ha="left" if len(gs) == 1 else "center", va="bottom", fontsize=7,
                rotation=30 if len(gs) <= 3 else 0, clip_on=False)
        if x0:
            ax.axvline(x0 - 0.5, color=MUTED, lw=0.4, ls="--")
        x0 = x1 + 1
    # cell-type blocks: coloured strip on the left, separators
    y0 = 0
    for name, rs in blocks:
        y1 = y0 + len(rs) - 1
        ax.add_patch(plt.Rectangle((-1.35, y0 - 0.45), 0.3, y1 - y0 + 0.9, color=POPULATION_COLORS.get(name, "#cccccc"),
                                   clip_on=False, lw=0))
        if y0:
            ax.plot([-0.6, nc - 0.4], [y0 - 0.5] * 2, color=MUTED, lw=0.5)
        y0 = y1 + 1
    ax.set_title(title, fontsize=8, loc="left", pad=46)
    cax = fig.add_axes([0.93, 0.55, 0.012, 0.25])
    cb = fig.colorbar(sca, cax=cax); cb.set_label("mean expression\n(scaled per gene)", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    for i, f in enumerate([0.1, 0.4, 0.7, 1.0]):
        ax.scatter([], [], s=f * 95 + 1, color="#bbbbbb", edgecolors=INK, linewidths=0.25, label=f"{int(f * 100)}%")
    ax.legend(title="nuclei\nexpressing", loc="upper left", bbox_to_anchor=(1.01, 0.42), frameon=False, fontsize=6.5,
              title_fontsize=6.5, labelspacing=0.9, handletextpad=0.4)
    save_figure(fig, FIG / stem)
    plt.close(fig)


def main():
    rows = [s for v in SUBPOPS.values() for s in v]
    dotplot("subpopulations", rows, list(SUBPOPS.items()), "F41_upr_dotplot_subpopulations",
            "Glial subpopulations")
    dotplot("population", POPULATIONS, [(p, [p]) for p in POPULATIONS], "F41_upr_dotplot_populations",
            "Cell populations")


if __name__ == "__main__":
    main()
