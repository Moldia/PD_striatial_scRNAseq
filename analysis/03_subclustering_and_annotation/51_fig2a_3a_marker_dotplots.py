"""51. Fig. 2A / 3A marker heatmaps redrawn as dot plots.

Genes: the curated marker lists behind the original heatmaps (juanma_original_code/notebooks/Astrocytes_Annotation_pipeline.ipynb
cell 40, Microglia_Annotation_pipeline.ipynb cell 36), in the same order. The astrocyte list's ependymal block (CFAP299, DNAH9,
DCDC1, SPAG17, CFAP47) is dropped because ependymal cells are not an astrocyte subtype in Fig. 2A.
Expression as in the original matrixplots: log-normalised counts, scaled per gene across the cells of the population
(sc.pp.scale, zero-centred), averaged per subpopulation (colour, clipped to ±2); dot size = fraction of nuclei with counts > 0.
Microglia include the perivascular macrophages (PM, a separate population in the snRNA object).
Output figures/51_fig2a_3a_dotplots/: F2A_marker_dotplot_astrocytes, F3A_marker_dotplot_microglia (+ _values.csv), and the
same plots with swapped axes (subtypes as rows, genes as columns): *_swapped. `--cached` redraws from the _values.csv files.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import FIGURES, GLIA_H5AD, glia_counts  # noqa: E402
from style import apply_style, save_figure, SUBTYPE_COLORS, CMAP_DIV, INK  # noqa: E402

FIG = FIGURES / "51_fig2a_3a_dotplots"; FIG.mkdir(parents=True, exist_ok=True)
# (populations, subpopulations in plot order, curated genes per subpopulation)
PANELS = {
    "Astrocytes": (["Astrocytes"], {
        "A0": ["CABLES1", "ARHGAP24", "RERG", "CACNA1A", "FAM66D"],
        "AR1": ["CRYAB", "FTL", "FTH1", "HSPA4L", "COX7C", "PRDX1"],
        "AR2": ["CHI3L1", "SOD2", "NRP1", "NRP2", "FN1"],
        "WMAs": ["RGS6", "CDH23", "LGR6", "LUZP2", "PEBP4"],
        "ARPs": ["CD44", "RYR3", "KAZN", "AQP1", "KCNQ5"],
        "SVZCs": ["ADAMTSL3", "CCDC85A", "FOS", "DGKB", "LRAT", "NCKAP5"]}),
    "Microglia": (["Microglia", "PM"], {
        "MH": ["CX3CR1", "SYNDIG1", "RASGEF1C", "KCNIP1", "NAALADL2", "FRMD4A", "FOXP2", "NLRP1"],
        "MH_HSP": ["HSP90AA1", "HSPH1", "CHORDC1", "HSPA1A", "HSPB1", "HSPA1B"],
        "M1": ["TMEM163", "SLC11A1", "BCL6", "SPP1", "LIMK2", "PVT1", "CD14"],
        "DAM": ["FTL", "APOE", "FTH1", "C1QB", "EIF1", "ATP5F1E", "C1QA", "HLA-DRA"],
        "PM": ["CD163", "F13A1", "MCTP1", "VAV3", "MRC1", "SELENOP"]}),
}
LABEL = {"MH_HSP": "MH-HSP", "WMAs": "WMA", "ARPs": "ARP", "SVZCs": "SVZC"}   # manuscript spelling
VLIM = 2.0
SIZE_MAX = 60   # marker area (pt^2) at fraction = 1


def compute(obs_all, pops, states, genes):
    sub = obs_all[obs_all.obs["population"].isin(pops).values].to_memory()
    sub = sub[sub.obs["subpopulations"].astype(str).isin(states).values].copy()
    sub.X = glia_counts(sub)   # layers["counts"] is wrong for astrocytes (step 38)
    sc.pp.normalize_total(sub, target_sum=1e4); sc.pp.log1p(sub)
    sub = sub[:, genes].copy()
    frac_src = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    sc.pp.scale(sub, zero_center=True)
    Z = np.asarray(sub.X)
    lab = sub.obs["subpopulations"].astype(str).values
    mean = pd.DataFrame({s: Z[lab == s].mean(axis=0) for s in states}, index=genes)
    frac = pd.DataFrame({s: (frac_src[lab == s] > 0).mean(axis=0) for s in states}, index=genes)
    n = pd.Series({s: int((lab == s).sum()) for s in states})
    return mean, frac, n


def draw(ct, mean, frac, n, blocks, stem):
    states, genes = list(mean.columns), list(mean.index)
    fig = plt.figure(figsize=(0.32 * len(states) + 2.2, 0.17 * len(genes) + 1.3))
    ax = fig.add_axes([0.30, 0.10, 0.36, 0.80])
    xx, yy = np.meshgrid(np.arange(len(states)), np.arange(len(genes)))
    sca = ax.scatter(xx.ravel(), yy.ravel(), s=frac.values.ravel() * SIZE_MAX, c=np.clip(mean.values, -VLIM, VLIM).ravel(),
                     cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, edgecolors=INK, linewidths=0.25)
    ax.set_xticks(range(len(states)))
    ax.set_xticklabels([f"{LABEL.get(s, s)}" for s in states], rotation=90)
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontstyle="italic", fontsize=6.5)
    ax.set_xlim(-0.6, len(states) - 0.4); ax.set_ylim(len(genes) - 0.5, -1.4)
    for j, s in enumerate(states):   # subpopulation colour strip on top
        ax.add_patch(plt.Rectangle((j - 0.45, -1.3), 0.9, 0.6, color=SUBTYPE_COLORS[s], clip_on=False, lw=0))
    i = 0
    for s, g in blocks.items():      # thin separators between the marker blocks of consecutive subpopulations
        i += len(g)
        if i < len(genes):
            ax.axhline(i - 0.5, color="#bdbdbd", lw=0.4)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"{ct} marker genes", fontsize=8, loc="left", pad=4)
    cax = fig.add_axes([0.74, 0.62, 0.035, 0.22])
    cb = fig.colorbar(sca, cax=cax); cb.set_label("Mean scaled\nexpression", fontsize=6); cb.ax.tick_params(labelsize=6)
    hs = [Line2D([], [], marker="o", ls="", markerfacecolor="#d9d9d9", markeredgecolor=INK, markeredgewidth=0.25,
                 markersize=np.sqrt(f * SIZE_MAX)) for f in (0.25, 0.5, 0.75, 1.0)]
    fig.legend(hs, ["25", "50", "75", "100"], title="% nuclei\nexpressing", loc="upper left", bbox_to_anchor=(0.72, 0.52),
               frameon=False, fontsize=6, title_fontsize=6, labelspacing=0.6)
    save_figure(fig, FIG / stem)
    plt.close(fig)
    out = mean.add_suffix("__mean_scaled").join(frac.add_suffix("__frac_expr"))
    out.to_csv(FIG / f"{stem}_values.csv")
    n.to_csv(FIG / f"{stem}_n_nuclei.csv", header=["n_nuclei"])


def draw_swapped(ct, mean, frac, blocks, stem):
    """Same values, subpopulations as rows and genes as columns."""
    states, genes = list(mean.columns), list(mean.index)
    w, h = 0.17 * len(genes) + 2.4, 0.26 * len(states) + 1.25
    fig = plt.figure(figsize=(w, h))
    y0, ah = 0.9 / h, 0.26 * len(states) / h
    ax = fig.add_axes([0.75 / w, y0, 0.17 * len(genes) / w, ah])
    xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(len(states)))
    sca = ax.scatter(xx.ravel(), yy.ravel(), s=frac.values.T.ravel() * SIZE_MAX,
                     c=np.clip(mean.values.T, -VLIM, VLIM).ravel(), cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM,
                     edgecolors=INK, linewidths=0.25)
    ax.set_yticks(range(len(states))); ax.set_yticklabels([LABEL.get(s, s) for s in states], fontsize=7)
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, fontstyle="italic", fontsize=6.5, rotation=90)
    ax.set_ylim(len(states) - 0.5, -0.5); ax.set_xlim(-1.4, len(genes) - 0.5)
    for i, s in enumerate(states):   # subpopulation colour strip on the left
        ax.add_patch(plt.Rectangle((-1.3, i - 0.45), 0.6, 0.9, color=SUBTYPE_COLORS[s], clip_on=False, lw=0))
    j = 0
    for s, g in blocks.items():      # thin separators between the marker blocks of consecutive subpopulations
        j += len(g)
        if j < len(genes):
            ax.axvline(j - 0.5, color="#bdbdbd", lw=0.4)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"{ct} marker genes", fontsize=8, loc="left", pad=4)
    x0 = (0.75 + 0.17 * len(genes) + 0.25) / w
    cax = fig.add_axes([x0, y0 + 0.5 * ah, 0.12 / w, 0.5 * ah])
    cb = fig.colorbar(sca, cax=cax); cb.set_label("Mean scaled\nexpression", fontsize=6); cb.ax.tick_params(labelsize=6)
    hs = [Line2D([], [], marker="o", ls="", markerfacecolor="#d9d9d9", markeredgecolor=INK, markeredgewidth=0.25,
                 markersize=np.sqrt(f * SIZE_MAX)) for f in (0.25, 0.5, 0.75, 1.0)]
    fig.legend(hs, ["25", "50", "75", "100"], title="% nuclei\nexpressing", loc="upper left", bbox_to_anchor=(x0 - 0.01, y0 + 0.42 * ah),
               frameon=False, fontsize=6, title_fontsize=6, labelspacing=0.4, ncol=2, columnspacing=0.6)
    save_figure(fig, FIG / f"{stem}_swapped")
    plt.close(fig)


def main():
    apply_style()
    if "--cached" in sys.argv:   # redraw from the stored values
        for ct, stem in [("Astrocytes", "F2A_marker_dotplot_astrocytes"), ("Microglia", "F3A_marker_dotplot_microglia")]:
            v = pd.read_csv(FIG / f"{stem}_values.csv", index_col=0)
            mean = v.filter(like="__mean_scaled").rename(columns=lambda c: c.split("__")[0])
            frac = v.filter(like="__frac_expr").rename(columns=lambda c: c.split("__")[0])
            n = pd.read_csv(FIG / f"{stem}_n_nuclei.csv", index_col=0).n_nuclei
            blocks = {s: [g for g in b if g in mean.index] for s, b in PANELS[ct][1].items()}
            draw(ct, mean, frac, n, blocks, stem)
            draw_swapped(ct, mean, frac, blocks, stem)
        return
    obs_all = ad.read_h5ad(GLIA_H5AD, backed="r")
    for ct, stem in [("Astrocytes", "F2A_marker_dotplot_astrocytes"), ("Microglia", "F3A_marker_dotplot_microglia")]:
        pops, blocks = PANELS[ct]
        genes = []
        for g in blocks.values():
            genes += [x for x in g if x not in genes]
        missing = [g for g in genes if g not in obs_all.var_names]
        if missing:
            print(f"{ct}: not in object, dropped: {missing}")
        genes = [g for g in genes if g in obs_all.var_names]
        blocks = {s: [g for g in b if g in obs_all.var_names] for s, b in blocks.items()}
        mean, frac, n = compute(obs_all, pops, list(blocks), genes)
        print(ct, "nuclei per subpopulation:", n.to_dict())
        draw(ct, mean, frac, n, blocks, stem)
        draw_swapped(ct, mean, frac, blocks, stem)


if __name__ == "__main__":
    main()
