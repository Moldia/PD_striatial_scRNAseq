"""Manuscript Fig. 1B (snRNA-seq glial UMAP + population frequencies by PD status and region) and Fig. 1C (marker dot
plot), redrawn for clarity with the manuscript population colours (style.POPULATION_COLORS).

1B: UMAP recomputed by 49a (no stored embedding), populations labelled on the map. Frequencies as % of nuclei pooled per
group, in two layouts: A, 100% stacked bars as in the original panel; B, one row per population on a log axis, so that
the small populations (lymphocytes, ependymal cells, ...) can be read.
1C: per population the 3 most specific genes among canonical markers (specificity = fraction expressing in the
population minus the highest fraction in any other population, fraction >= 30%); dot size = % of nuclei expressing,
colour = mean log-normalised expression scaled 0-1 per gene.
Outputs figures/49_fig1bc/F50_fig1b_{A_stacked,B_log}, F50_fig1b_umap, F51_fig1c_dotplot (.pdf/.png) and
results/49_fig1bc/{fig1b_frequencies,fig1c_markers}.csv.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
from style import apply_style, save_figure, POPULATION_COLORS, CONDITION_COLORS, INK, MUTED, GRID, CMAP_SEQ

FIGDIR = Path(__file__).resolve().parents[2] / "figures" / "49_fig1bc"
IN = RESULTS / "49_fig1bc"
MM = 1 / 25.4
POPS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs", "Vascular", "PM", "Fibroblasts", "Lymphocytes", "EpCs"]
LABEL = {"PM": "Perivascular macrophages", "EpCs": "Ependymal cells", "Vascular": "Vascular cells"}
SHORT = {"PM": "PVMs", "EpCs": "Ependymal", "Vascular": "Vascular"}
GROUPS = [("Condition", "Control"), ("Condition", "PD"), ("Region", "Caudate"), ("Region", "Putamen")]
REGION_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}   # as Fig. 1D (step 48)
CANDIDATES = {
    "Astrocytes": ["AQP4", "GFAP", "SLC1A2", "GJA1", "ALDH1L1", "SLC1A3"],
    "Microglia": ["P2RY12", "CX3CR1", "CSF1R", "DOCK8", "C3", "TMEM119"],
    "Oligodendrocytes": ["MOG", "MOBP", "PLP1", "ST18", "MBP", "OPALIN"],
    "OPCs": ["PDGFRA", "VCAN", "PTPRZ1", "OLIG1", "MEGF11", "BCAN"],
    "Vascular": ["FLT1", "CLDN5", "VWF", "RGS5", "PDGFRB", "ABCB1"],
    "PM": ["MRC1", "F13A1", "LYVE1", "CD163", "SIGLEC1"],
    "Fibroblasts": ["DCN", "COL1A2", "LAMA2", "CEMIP", "COL1A1", "SLC6A13"],
    "Lymphocytes": ["CD3E", "PTPRC", "SKAP1", "IL7R", "CD247", "THEMIS"],
    "EpCs": ["FOXJ1", "CFAP299", "SPAG17", "CFAP43", "DNAH12", "RSPH1"],
}
N_MARKERS = 3
FS = 6
# label positions (UMAP units) for the small populations, drawn off the cloud with a leader line; layout of the 49a
# embedding (seed 0). The other populations are labelled at their median.
CALLOUT = {"PM": (13.6, 13.4), "Vascular": (8.0, 6.0), "Fibroblasts": (2.4, 13.2), "Lymphocytes": (6.6, 3.6)}


def tag(t, p):
    """Population name on its colour (white text on the dark ependymal green)."""
    t.set_bbox(dict(boxstyle="square,pad=0.15", fc=POPULATION_COLORS[p], ec="none"))
    if p == "EpCs":
        t.set_color("white")


def label(p, short=False):
    return (SHORT if short else LABEL).get(p, p)


def umap_panel(ax, u):
    rng = np.random.default_rng(0)
    o = rng.permutation(len(u))
    ax.scatter(u["UMAP1"].values[o], u["UMAP2"].values[o], s=0.15, lw=0, rasterized=True,
               c=u["population"].map(POPULATION_COLORS).values[o])
    for p in POPS:
        d = u[u["population"] == p]
        x, y = np.median(d["UMAP1"]), np.median(d["UMAP2"])
        if p in CALLOUT:
            tx, ty = CALLOUT[p]
            ax.annotate(label(p, short=True), xy=(x, y), xytext=(tx, ty), fontsize=FS, ha="center", va="center",
                        color=INK, arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1, shrinkB=0))
        else:
            ax.text(x, y, label(p, short=True), fontsize=FS, ha="center", va="center", color=INK,
                    path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
    ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal", adjustable="datalim")
    for s in ax.spines.values():
        s.set_visible(False)
    # small axis arrows in the lower-left corner
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); L = 0.14
    for dx, dy, t, kw in [(L, 0, "UMAP1", dict(ha="left", va="top")), (0, L, "UMAP2", dict(ha="right", va="bottom",
                                                                                          rotation=90))]:
        ax.annotate("", xy=(0 + dx, 0 + dy), xytext=(0, 0), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK, mutation_scale=5))
        ax.text(dx * 0.5 if dx else -0.01, dy * 0.5 if dy else -0.01, t, transform=ax.transAxes, fontsize=FS - 1,
                color=MUTED, **({"ha": "center", "va": "top"} if dx else {"ha": "right", "va": "center",
                                                                            "rotation": 90}))
    ax.set_title(f"snRNA-seq, {len(u):,} glial and non-neuronal nuclei", fontsize=FS, color=INK, pad=2)


def frequencies(u):
    rows = []
    for col, g in GROUPS:
        d = u[u[col] == g]
        c = d["population"].value_counts()
        for p in POPS:
            rows.append(dict(group=g, factor=col, population=p, n=int(c.get(p, 0)), n_group=len(d),
                             pct=100 * c.get(p, 0) / len(d)))
    return pd.DataFrame(rows)


def stacked_panel(ax, f):
    ys = {"Control": 0, "PD": 1, "Caudate": 2.5, "Putamen": 3.5}
    for g, y in ys.items():
        d = f[f["group"] == g].set_index("population")
        left = 0
        for p in POPS:
            w = d.loc[p, "pct"]
            ax.barh(y, w, left=left, height=0.8, color=POPULATION_COLORS[p], lw=0.3, edgecolor="white")
            if w >= 6:
                ax.text(left + w / 2, y, f"{w:.0f}", fontsize=FS - 1, ha="center", va="center", color=INK)
            left += w
        ax.text(101, y, f"{int(d['n_group'].iloc[0]):,}", fontsize=FS - 1, va="center", color=MUTED)
    ax.set_yticks(list(ys.values())); ax.set_yticklabels(list(ys.keys()), fontsize=FS)
    ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.set_xlabel("% of nuclei", fontsize=FS); ax.tick_params(labelsize=FS - 1, length=2)
    ax.text(101, -0.75, "nuclei", fontsize=FS - 1, color=MUTED, va="center")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    h = [plt.Rectangle((0, 0), 1, 1, color=POPULATION_COLORS[p]) for p in POPS]
    ax.legend(h, [label(p) for p in POPS], fontsize=FS - 1, frameon=False, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, -0.32), handlelength=0.9, handleheight=0.9, columnspacing=0.8, labelspacing=0.3)


def log_panel(axs, f):
    for ax, (factor, groups, colors) in zip(axs, [("Condition", ["Control", "PD"], CONDITION_COLORS),
                                                    ("Region", ["Caudate", "Putamen"], REGION_COLORS)]):
        for i, p in enumerate(POPS):
            v = [f[(f["group"] == g) & (f["population"] == p)]["pct"].iloc[0] for g in groups]
            ax.plot(v, [i, i], color=GRID, lw=1.2, zorder=1)
            for g, x in zip(groups, v):
                ax.scatter(x, i, s=16, color=colors[g], edgecolor=INK, lw=0.3, zorder=2)
        ax.set_xscale("log"); ax.set_xlim(0.05, 100)
        ax.set_xticks([0.1, 1, 10, 100]); ax.set_xticklabels(["0.1", "1", "10", "100"])
        ax.set_ylim(len(POPS) - 0.5, -0.5); ax.set_yticks(range(len(POPS)))
        ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.tick_params(labelsize=FS - 1, length=2); ax.set_xlabel("% of nuclei", fontsize=FS)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(handles=[Line2D([], [], marker="o", ls="", color=colors[g], markeredgecolor=INK, mew=0.3, ms=4,
                                  label=g) for g in groups], fontsize=FS - 1, frameon=False, loc="lower center",
                  bbox_to_anchor=(0.5, 1.0), ncol=1, handletextpad=0.1, labelspacing=0.2, borderaxespad=0.2)
    axs[0].set_yticklabels([label(p) for p in POPS], fontsize=FS)
    for t, p in zip(axs[0].get_yticklabels(), POPS):
        tag(t, p)
    axs[1].set_yticklabels([])


def pick_markers(stats):
    mean, frac = stats.loc["mean"], stats.loc["frac"]
    rows = []
    for p in POPS:
        others = [q for q in POPS if q != p]
        for gname in [x for x in CANDIDATES[p] if x in frac.columns]:
            rows.append(dict(population=p, gene=gname, frac_in=frac.loc[p, gname],
                             frac_other_max=frac.loc[others, gname].max(),
                             specificity=frac.loc[p, gname] - frac.loc[others, gname].max()))
    c = pd.DataFrame(rows)
    c = c[c["frac_in"] >= 0.3].sort_values("specificity", ascending=False)
    chosen = c.groupby("population", sort=False).head(N_MARKERS).copy()
    chosen["population"] = pd.Categorical(chosen["population"], POPS)
    return c, chosen.sort_values(["population", "specificity"], ascending=[True, False])


def dotplot(ax, cax, sax, stats, chosen):
    genes = chosen["gene"].tolist()
    mean, frac = stats.loc["mean"].loc[POPS, genes], stats.loc["frac"].loc[POPS, genes]
    scaled = (mean - mean.min()) / (mean.max() - mean.min())
    yy, xx = np.meshgrid(range(len(POPS)), range(len(genes)), indexing="ij")
    smax = 34
    sc = ax.scatter(xx.ravel(), yy.ravel(), s=smax * frac.values.ravel(), c=scaled.values.ravel(), cmap=CMAP_SEQ,
                    vmin=0, vmax=1, edgecolor=INK, lw=0.2)
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=FS - 0.5, style="italic")
    ax.set_yticks(range(len(POPS))); ax.set_yticklabels([label(p) for p in POPS], fontsize=FS)
    # colour key as squares left of the axis (label boxes would touch at this row spacing)
    ax.scatter(np.full(len(POPS), -1.25), range(len(POPS)), marker="s", s=14, clip_on=False,
               c=[POPULATION_COLORS[p] for p in POPS], lw=0)
    ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(len(POPS) - 0.5, -0.5)
    ax.tick_params(axis="x", length=0, pad=1.5); ax.tick_params(axis="y", length=0, pad=9)
    # population brackets above the genes
    pos = chosen.reset_index(drop=True).groupby("population", observed=True).apply(lambda d: (d.index.min(), d.index.max()))
    for p, (a, b) in pos.items():
        ax.plot([a - 0.3, b + 0.3], [-1.0, -1.0], color=POPULATION_COLORS[p], lw=2.2, clip_on=False,
                solid_capstyle="butt")
    for s in ax.spines.values():
        s.set_linewidth(0.4); s.set_color(MUTED)
    cb = plt.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_label("Mean expression\n(scaled per gene)", fontsize=FS - 1, labelpad=1)
    cb.ax.tick_params(labelsize=FS - 1, length=1.5, pad=1); cb.outline.set_linewidth(0.3)
    cb.set_ticks([0, 1])
    sax.set_axis_off()
    for i, v in enumerate([25, 50, 75, 100]):
        sax.scatter(i, 0, s=smax * v / 100, color="white", edgecolor=INK, lw=0.3)
        sax.text(i, -0.9, str(v), fontsize=FS - 1, ha="center", va="top")
    sax.set_xlim(-0.6, 3.6); sax.set_ylim(-2, 1)
    sax.set_title("% nuclei expressing", fontsize=FS - 1, pad=1)


def main():
    apply_style()
    u = pd.read_parquet(IN / "umap.parquet")
    u = u[u["population"].isin(POPS)]
    stats = pd.read_parquet(IN / "population_gene_stats.parquet")
    f = frequencies(u); f.to_csv(IN / "fig1b_frequencies.csv", index=False)
    cand, chosen = pick_markers(stats)
    cand.to_csv(IN / "fig1c_marker_candidates.csv", index=False); chosen.to_csv(IN / "fig1c_markers.csv", index=False)

    # 1B, variant A: UMAP + stacked bars (original layout), 110 x 58 mm
    fig = plt.figure(figsize=(110 * MM, 62 * MM))
    ax_u = fig.add_axes([0.0, 0.04, 0.52, 0.9]); umap_panel(ax_u, u)
    ax_b = fig.add_axes([0.63, 0.47, 0.30, 0.42]); stacked_panel(ax_b, f)
    save_figure(fig, FIGDIR / "F50_fig1b_A_stacked", dpi=600); plt.close(fig)

    # 1B, variant B: UMAP + per-population log-scale frequencies
    fig = plt.figure(figsize=(110 * MM, 58 * MM))
    ax_u = fig.add_axes([0.0, 0.03, 0.5, 0.9]); umap_panel(ax_u, u)
    axs = [fig.add_axes([0.68, 0.14, 0.15, 0.68]), fig.add_axes([0.845, 0.14, 0.15, 0.68])]
    log_panel(axs, f)
    save_figure(fig, FIGDIR / "F50_fig1b_B_log", dpi=600); plt.close(fig)

    # UMAP alone (for assembly in Illustrator)
    fig = plt.figure(figsize=(58 * MM, 55 * MM))
    umap_panel(fig.add_axes([0, 0, 1, 0.94]), u)
    save_figure(fig, FIGDIR / "F50_fig1b_umap", dpi=600); plt.close(fig)

    # 1C dot plot, 71 mm wide; rows 2.2 mm apart, just above the diameter of the largest dot (sqrt(34) pt = 2.06 mm)
    W, H, ROW = 71, 44, 2.2
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax_h = ROW * len(POPS)
    ax = fig.add_axes([17.75 / W, 21 / H, 51.8 / W, ax_h / H])
    cax = fig.add_axes([6 / W, 7.0 / H, 14 / W, 1.4 / H]); sax = fig.add_axes([32 / W, 1.2 / H, 22 / W, 7.5 / H])
    dotplot(ax, cax, sax, stats, chosen)
    save_figure(fig, FIGDIR / "F51_fig1c_dotplot"); plt.close(fig)
    print(chosen.to_string(index=False))


if __name__ == "__main__":
    main()
