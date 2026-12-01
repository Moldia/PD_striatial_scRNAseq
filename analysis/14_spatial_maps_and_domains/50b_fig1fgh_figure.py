"""Manuscript Fig. 1F (Xenium spatial maps, cell population and domain), 1G (domain composition per sample) and 1H
(cell populations per domain), redrawn with the manuscript palettes (style.POPULATION_COLORS, style.DOMAIN_COLORS) and
donor codes (common.anon; replicate = code + C/P).

1G, four layouts:
  A  original: one stacked bar per sample (sorted by PD status, region, grey-matter fraction), cells per sample above,
     PD status and region strips below;
  B  grouped: the four PD status x region groups separated, donor codes under the bars;
  C  per domain: % of cells per sample on a log axis, control vs PD, caudate and putamen side by side, Mann-Whitney U
     test per domain and region (BH within region);
  D  heatmap: samples x domains, % of cells (log colour), grouped as in B, cells per sample above.
1H, two layouts: A stacked bars of populations within each domain plus cells per domain (original); B enrichment
heatmap, log2(observed / expected) fraction of each population in each domain, with the % of the domain in each cell.
1F: one sample per PD status x region, chosen as the sample with the most domains above 1% of cells and, among those,
the domain composition closest to its group median (results/50_fig1fgh/fig1f_sample_ranking.csv lists the
alternatives); top row cells coloured by population (low-quality and missegmented cells in light grey), bottom row by
domain; all panels on the same scale (scale bar 2 mm). F54_fig1f_all_sections_domains shows every section by
domain, to choose other samples.
Low-quality and missegmented cells are excluded from 1H and kept in 1F/1G (they have a domain).
Outputs figures/50_fig1fgh/F52_fig1g_{A..D}, F53_fig1h_{A,B}, F54_fig1f_spatial (.pdf/.png) and tables in
results/50_fig1fgh/.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, anon, bh
from style import (apply_style, save_figure, POPULATION_COLORS, DOMAIN_COLORS, CONDITION_COLORS, INK, MUTED, GRID,
                   CMAP_SEQ, CMAP_DIV, heatmap)

FIGDIR = Path(__file__).resolve().parents[2] / "figures" / "50_fig1fgh"
OUT = RESULTS / "50_fig1fgh"
MM = 1 / 25.4
FS = 6
DOMAINS = ["Striatal grey matter", "White matter", "Vasculature rich region", "Lateral ventricle",
           "Non-striatal gray matter", "D1D2 rich region", "unassigned"]
DLABEL = {"Striatal grey matter": "Striatal GM", "White matter": "WM", "Vasculature rich region": "Vasculature",
          "Lateral ventricle": "Lateral ventricle", "Non-striatal gray matter": "Non-striatal GM",
          "D1D2 rich region": "D1D2-rich", "unassigned": "Unassigned"}
POPS = ["MSN", "Interneuron", "Excitatory", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia", "Macrophages",
        "Lymphocytes", "Vascular", "Fibroblasts", "EpCs"]
PLABEL = {"MSN": "MSNs", "Interneuron": "Interneurons", "Excitatory": "Excitatory neurons", "EpCs": "Ependymal cells",
          "Vascular": "Vascular cells"}
LOWQ = ["Low quality", "Missegmented"]
LOWQ_COLOR = "#e3e3e3"
REGION_NAME = {"C": "Caudate", "P": "Putamen"}
REGION_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}   # as Fig. 1D (step 48)
GROUPS = [("Control", "Caudate"), ("Control", "Putamen"), ("PD", "Caudate"), ("PD", "Putamen")]


def load():
    x = pd.read_parquet(OUT / "xenium_cells.parquet")
    x["condition"] = x["Disease"].astype(str).map({"PD": "PD", "control": "Control"})
    x["Region"] = x["region"].astype(str).map(REGION_NAME)
    x["code"] = x["sample"].astype(str).map(anon) + x["region"].astype(str)
    x["domain"] = x["domain_annotated"].astype(str)
    x["pop"] = x["level_2"].astype(str)
    return x


def sample_table(x):
    """Per replicate: metadata, cells, % of cells per domain."""
    meta = x.drop_duplicates("code").set_index("code")[["condition", "Region", "sample"]]
    ct = pd.crosstab(x["code"], x["domain"]).reindex(columns=DOMAINS, fill_value=0)
    pct = 100 * ct.div(ct.sum(1), axis=0)
    t = meta.join(pct).assign(n_cells=ct.sum(1))
    t["group"] = list(zip(t["condition"], t["Region"]))
    return t


def ordered(t, gaps=False):
    """Sample order: groups in GROUPS order, grey-matter fraction descending inside each; x positions with gaps."""
    order, xs, pos = [], [], 0.0
    for g in GROUPS:
        d = t[t["group"] == g].sort_values("Striatal grey matter", ascending=False)
        for c in d.index:
            order.append(c); xs.append(pos); pos += 1
        if gaps:
            pos += 1.2
    return order, np.array(xs)


def strip_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=FS - 1, length=2, pad=1)


def domain_legend(fig, anchor, ncol=4, domains=DOMAINS):
    h = [plt.Rectangle((0, 0), 1, 1, color=DOMAIN_COLORS[d]) for d in domains]
    fig.legend(h, [DLABEL[d] for d in domains], fontsize=FS - 1, frameon=False, ncol=ncol, loc="upper center",
               bbox_to_anchor=anchor, handlelength=0.9, handleheight=0.9, columnspacing=0.8, labelspacing=0.3)


def stacked_samples(ax, t, order, xs):
    bottom = np.zeros(len(order))
    for d in DOMAINS:
        v = t.loc[order, d].values
        ax.bar(xs, v, bottom=bottom, width=0.92 if len(xs) else 1, color=DOMAIN_COLORS[d], lw=0)
        bottom += v
    ax.set_ylim(0, 100); ax.set_xlim(xs.min() - 0.6, xs.max() + 0.6)
    ax.set_ylabel("% of cells", fontsize=FS); strip_axes(ax)


def counts_bar(ax, t, order, xs):
    ax.bar(xs, t.loc[order, "n_cells"].values / 1000, width=0.92, color="#9a9a9a", lw=0)
    ax.set_xlim(xs.min() - 0.6, xs.max() + 0.6); ax.set_xticks([])
    ax.set_ylabel("Cells\n(×1,000)", fontsize=FS - 1); strip_axes(ax)
    ax.spines["bottom"].set_visible(False)


def fig1g_A(t):
    order, xs = ordered(t)
    fig = plt.figure(figsize=(90 * MM, 44 * MM))
    axc = fig.add_axes([0.1, 0.78, 0.88, 0.14]); counts_bar(axc, t, order, xs)
    ax = fig.add_axes([0.1, 0.3, 0.88, 0.46]); stacked_samples(ax, t, order, xs); ax.set_xticks([])
    for i, (col, cmap, lab) in enumerate([("condition", CONDITION_COLORS, "PD status"), ("Region", REGION_COLORS,
                                                                                         "Region")]):
        s = fig.add_axes([0.1, 0.245 - i * 0.05, 0.88, 0.04])
        s.bar(xs, 1, width=1, color=[cmap[v] for v in t.loc[order, col]], lw=0)
        s.set_xlim(ax.get_xlim()); s.set_axis_off()
        s.text(-0.005, 0.5, lab, transform=s.transAxes, ha="right", va="center", fontsize=FS - 1)
    labs = ["Control", "PD"] + list(REGION_COLORS)
    h = [plt.Rectangle((0, 0), 1, 1, color={**CONDITION_COLORS, **REGION_COLORS}[k]) for k in labs]
    fig.legend(h, labs,
               fontsize=FS - 1, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.54, 0.15),
               handlelength=0.9, handleheight=0.9, columnspacing=0.8)
    domain_legend(fig, (0.54, 0.075), ncol=7)
    return fig


def fig1g_B(t):
    order, xs = ordered(t, gaps=True)
    fig = plt.figure(figsize=(90 * MM, 46 * MM))
    axc = fig.add_axes([0.1, 0.77, 0.88, 0.13]); counts_bar(axc, t, order, xs)
    ax = fig.add_axes([0.1, 0.3, 0.88, 0.45]); stacked_samples(ax, t, order, xs)
    ax.set_xticks(xs); ax.set_xticklabels(order, rotation=90, fontsize=FS - 1.5); ax.tick_params(axis="x", length=0)
    for g in GROUPS:
        gx = xs[[t.loc[c, "group"] == g for c in order]]
        axc.text(gx.mean(), 1.08, f"{g[0]}, {g[1]}", transform=axc.get_xaxis_transform(), ha="center", va="bottom",
                 fontsize=FS - 0.5, color=INK)
        axc.plot([gx.min() - 0.4, gx.max() + 0.4], [1.04, 1.04], transform=axc.get_xaxis_transform(),
                 color=CONDITION_COLORS[g[0]], lw=2, clip_on=False, solid_capstyle="butt")
    domain_legend(fig, (0.54, 0.09), ncol=7)
    return fig


def fig1g_C(t):
    rows = []
    doms = [d for d in DOMAINS if d != "unassigned"]
    for reg in ["Caudate", "Putamen"]:
        for d in doms:
            a = t[(t["Region"] == reg) & (t["condition"] == "Control")][d]
            b = t[(t["Region"] == reg) & (t["condition"] == "PD")][d]
            p = mannwhitneyu(a, b).pvalue if (a.sum() + b.sum()) > 0 else np.nan
            rows.append(dict(region=reg, domain=d, median_control=a.median(), median_pd=b.median(), p=p,
                             n_control=len(a), n_pd=len(b)))
    st = pd.DataFrame(rows)
    st["q"] = st.groupby("region")["p"].transform(bh)
    st.to_csv(OUT / "fig1g_domain_pd_vs_control.csv", index=False)
    fig, axs = plt.subplots(1, 2, figsize=(90 * MM, 46 * MM), sharey=True)
    rng = np.random.default_rng(0)
    floor = 0.01
    for ax, reg in zip(axs, ["Caudate", "Putamen"]):
        for i, d in enumerate(doms):
            for j, cond in enumerate(["Control", "PD"]):
                v = np.clip(t[(t["Region"] == reg) & (t["condition"] == cond)][d].values, floor, None)
                y = i + (j - 0.5) * 0.36 + rng.uniform(-0.08, 0.08, len(v))
                ax.scatter(v, y, s=6, color=CONDITION_COLORS[cond], edgecolor=INK, lw=0.25, zorder=2)
                ax.plot([np.median(v)] * 2, [i + (j - 0.5) * 0.36 - 0.15, i + (j - 0.5) * 0.36 + 0.15], color=INK,
                        lw=0.8, zorder=3)
            q = st[(st["region"] == reg) & (st["domain"] == d)]["q"].iloc[0]
            ax.text(130, i, "n.s." if not q < 0.05 else f"q = {q:.2g}", fontsize=FS - 1.5, va="center", color=MUTED)
        ax.set_xscale("log"); ax.set_xlim(floor * 0.7, 100)
        ax.set_xticks([0.01, 0.1, 1, 10, 100]); ax.set_xticklabels(["≤0.01", "0.1", "1", "10", "100"])
        ax.set_title(reg, fontsize=FS, pad=2); ax.set_xlabel("% of cells per sample", fontsize=FS)
        ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True); strip_axes(ax)
        for i in range(len(doms) - 1):
            ax.axhline(i + 0.5, color=GRID, lw=0.4)
    axs[0].set_yticks(range(len(doms))); axs[0].set_yticklabels([DLABEL[d] for d in doms], fontsize=FS)
    axs[0].set_ylim(len(doms) - 0.5, -0.5)
    for tl, d in zip(axs[0].get_yticklabels(), doms):
        tl.set_bbox(dict(boxstyle="square,pad=0.15", fc=DOMAIN_COLORS[d], ec="none", alpha=0.6))
    axs[1].legend(handles=[Line2D([], [], marker="o", ls="", color=CONDITION_COLORS[c], markeredgecolor=INK, mew=0.3,
                                  ms=3.5, label=c) for c in ["Control", "PD"]], fontsize=FS - 1, frameon=False,
                  loc="lower left", bbox_to_anchor=(0.0, 1.06), ncol=2, handletextpad=0.1, borderaxespad=0)
    fig.subplots_adjust(left=0.22, right=0.9, wspace=0.35, bottom=0.17, top=0.86)
    return fig


def fig1g_D(t):
    order, xs = ordered(t, gaps=True)
    M = t.loc[order, DOMAINS].T.values
    fig = plt.figure(figsize=(90 * MM, 40 * MM))
    axc = fig.add_axes([0.17, 0.76, 0.72, 0.14]); counts_bar(axc, t, order, xs)
    ax = fig.add_axes([0.17, 0.3, 0.72, 0.44])
    W = np.full((len(DOMAINS), int(xs.max()) + 1), np.nan)
    W[:, xs.astype(int)] = np.where(M > 0, M, np.nan)
    qm = heatmap(ax, W, cmap=CMAP_SEQ, vmin=None, vmax=None)
    qm.set_norm(LogNorm(0.01, 100))
    ax.set_xlim(xs.min() - 0.5, xs.max() + 0.5); axc.set_xlim(ax.get_xlim())
    ax.set_xticks(xs); ax.set_xticklabels(order, rotation=90, fontsize=FS - 1.5); ax.tick_params(length=0, pad=1)
    ax.set_yticks(range(len(DOMAINS))); ax.set_yticklabels([DLABEL[d] for d in DOMAINS], fontsize=FS - 0.5)
    for s in ax.spines.values():
        s.set_visible(False)
    for g in GROUPS:
        gx = xs[[t.loc[c, "group"] == g for c in order]]
        axc.text(gx.mean(), 1.08, f"{g[0]}, {g[1]}", transform=axc.get_xaxis_transform(), ha="center", va="bottom",
                 fontsize=FS - 0.5)
        axc.plot([gx.min() - 0.4, gx.max() + 0.4], [1.04, 1.04], transform=axc.get_xaxis_transform(),
                 color=CONDITION_COLORS[g[0]], lw=2, clip_on=False, solid_capstyle="butt")
    for i, d in enumerate(DOMAINS):
        ax.add_patch(plt.Rectangle((xs.min() - 1.6, i - 0.4), 0.8, 0.8, color=DOMAIN_COLORS[d], clip_on=False, lw=0))
    ax.tick_params(axis="y", pad=7)
    cax = fig.add_axes([0.91, 0.3, 0.015, 0.44])
    cb = plt.colorbar(qm, cax=cax); cb.set_label("% of cells", fontsize=FS - 1, labelpad=1)
    cb.set_ticks([0.01, 0.1, 1, 10, 100]); cb.set_ticklabels(["0.01", "0.1", "1", "10", "100"])
    cb.ax.minorticks_off(); cb.ax.tick_params(labelsize=FS - 1.5, length=1.5); cb.outline.set_linewidth(0.3)
    return fig


def domain_pop(x):
    g = x[~x["pop"].isin(LOWQ)]
    ct = pd.crosstab(g["domain"], g["pop"]).reindex(index=DOMAINS, columns=POPS, fill_value=0)
    return ct


def fig1h_A(ct):
    frac = 100 * ct.div(ct.sum(1), axis=0)
    fig = plt.figure(figsize=(90 * MM, 40 * MM))
    ax = fig.add_axes([0.2, 0.36, 0.56, 0.58]); axn = fig.add_axes([0.79, 0.36, 0.17, 0.58], sharey=ax)
    y = np.arange(len(DOMAINS)); left = np.zeros(len(DOMAINS))
    for p in POPS:
        ax.barh(y, frac[p].values, left=left, height=0.8, color=POPULATION_COLORS[p], lw=0)
        left += frac[p].values
    ax.set_xlim(0, 100); ax.set_ylim(len(DOMAINS) - 0.5, -0.5)
    ax.set_yticks(y); ax.set_yticklabels([DLABEL[d] for d in DOMAINS], fontsize=FS)
    for i, d in enumerate(DOMAINS):
        ax.add_patch(plt.Rectangle((-4.5, i - 0.35), 3.2, 0.7, color=DOMAIN_COLORS[d], clip_on=False, lw=0))
    ax.set_xlabel("% of cells in the domain", fontsize=FS); strip_axes(ax)
    ax.tick_params(axis="y", length=0, pad=10)
    ax.spines["left"].set_visible(False)
    n = ct.sum(1).values
    axn.barh(y, n, height=0.8, color="#9a9a9a", lw=0); axn.set_xscale("log"); axn.set_xlim(1e2, 3e6)
    axn.set_xticks([1e3, 1e4, 1e5, 1e6]); axn.set_xticklabels([r"$10^3$", r"$10^4$", r"$10^5$", r"$10^6$"])
    axn.set_xlabel("Cells", fontsize=FS); strip_axes(axn); plt.setp(axn.get_yticklabels(), visible=False)
    axn.tick_params(axis="y", length=0)
    h = [plt.Rectangle((0, 0), 1, 1, color=POPULATION_COLORS[p]) for p in POPS]
    fig.legend(h, [PLABEL.get(p, p) for p in POPS], fontsize=FS - 1, frameon=False, ncol=6, loc="upper center",
               bbox_to_anchor=(0.55, 0.17), handlelength=0.9, handleheight=0.9, columnspacing=0.7, labelspacing=0.3)
    return fig


def fig1h_B(ct):
    frac = ct.div(ct.sum(1), axis=0)
    expected = ct.sum(0) / ct.values.sum()
    enr = np.log2((frac + 1e-6) / expected)
    enr = enr.where(ct > 0)
    fig = plt.figure(figsize=(90 * MM, 44 * MM))
    ax = fig.add_axes([0.2, 0.08, 0.66, 0.6])
    qm = heatmap(ax, enr.values, cmap=CMAP_DIV)
    qm.set_norm(TwoSlopeNorm(0, -4, 4))
    for i in range(len(DOMAINS)):
        for j in range(len(POPS)):
            v = 100 * frac.values[i, j]
            if v >= 0.5:
                ax.text(j, i, f"{v:.0f}" if v >= 1 else "<1", fontsize=FS - 1.5, ha="center", va="center",
                        color="white" if abs(enr.values[i, j]) > 2.5 else INK)
    ax.set_yticks(range(len(DOMAINS))); ax.set_yticklabels([DLABEL[d] for d in DOMAINS], fontsize=FS)
    ax.xaxis.tick_top(); ax.set_xticks(range(len(POPS)))
    ax.set_xticklabels([PLABEL.get(p, p) for p in POPS], rotation=60, ha="left", fontsize=FS - 0.5)
    ax.tick_params(length=0, pad=6)
    for j, p in enumerate(POPS):
        ax.add_patch(plt.Rectangle((j - 0.4, -1.0), 0.8, 0.35, color=POPULATION_COLORS[p], clip_on=False, lw=0))
    for i, d in enumerate(DOMAINS):
        ax.add_patch(plt.Rectangle((-1.0, i - 0.4), 0.35, 0.8, color=DOMAIN_COLORS[d], clip_on=False, lw=0))
    for s in ax.spines.values():
        s.set_visible(False)
    cax = fig.add_axes([0.89, 0.08, 0.018, 0.6])
    cb = plt.colorbar(qm, cax=cax); cb.set_label("log2 enrichment\n(observed / expected)", fontsize=FS - 1, labelpad=1)
    cb.ax.tick_params(labelsize=FS - 1.5, length=1.5); cb.outline.set_linewidth(0.3)
    return fig


MIN_CELLS = 30000


def pick_samples(t):
    """Per group, the study-cohort sample (not N1-N4, the Xenium-only donors) with >= MIN_CELLS cells whose domain
    composition is closest (L1) to the group median."""
    med = t.groupby("group")[DOMAINS].median()
    r = t.copy()
    r["l1_to_group_median"] = [np.abs(r.loc[c, DOMAINS].values - med.loc[[g]].values[0]).sum()
                               for c, g in zip(r.index, r["group"])]
    r["eligible"] = (r["n_cells"] >= MIN_CELLS) & ~r.index.str.startswith("N")
    r = r.sort_values(["eligible", "l1_to_group_median"], ascending=[False, True])
    r["rank_in_group"] = r.groupby("group").cumcount() + 1
    r.drop(columns="group").to_csv(OUT / "fig1f_sample_ranking.csv")
    return [r[r["group"] == g].index[0] for g in GROUPS], r


def section_extent(d):
    return d["x"].max() - d["x"].min(), d["y"].max() - d["y"].min()


def draw_section(ax, d, colors, half_w, half_h, s, order=None):
    cx, cy = (d["x"].max() + d["x"].min()) / 2, (d["y"].max() + d["y"].min()) / 2
    o = slice(None) if order is None else order
    ax.scatter(d["x"].values[o], d["y"].values[o], s=s, lw=0, c=colors[o], rasterized=True)
    ax.set_xlim(cx - half_w, cx + half_w); ax.set_ylim(cy + half_h, cy - half_h)   # same scale in every panel
    ax.set_aspect("equal"); ax.set_axis_off()


def fig1f(x, t, picks):
    ext = np.array([section_extent(x[x["code"] == c]) for c in picks])
    half_w, half_h = ext[:, 0].max() / 2 * 1.02, ext[:, 1].max() / 2 * 1.02
    fig, axs = plt.subplots(2, 4, figsize=(91 * MM, 70 * MM))   # fills the 91 x 70 mm slot of the Fig. 1 layout
    for j, code in enumerate(picks):
        d = x[x["code"] == code]
        lowq = d["pop"].isin(LOWQ).values
        cpop = np.where(lowq, LOWQ_COLOR, d["pop"].map(POPULATION_COLORS).fillna(LOWQ_COLOR).values)
        draw_section(axs[0, j], d, cpop, half_w, half_h, s=0.12, order=np.argsort(~lowq, kind="stable"))
        draw_section(axs[1, j], d, d["domain"].map(DOMAIN_COLORS).values, half_w, half_h, s=0.12)
        row = t.loc[code]
        axs[0, j].set_title(f"{row['condition']}, {row['Region']} ({code})", fontsize=FS - 0.5, pad=1)
    ax = axs[1, 0]; x0 = ax.get_xlim()[0]; y0 = ax.get_ylim()[0]
    ax.plot([x0, x0 + 2000], [y0, y0], color=INK, lw=1, solid_capstyle="butt", clip_on=False)
    ax.text(x0 + 1000, y0 + 0.03 * (2 * half_h), "2 mm", fontsize=FS - 1, ha="center", va="top")
    hp = [plt.Rectangle((0, 0), 1, 1, color=POPULATION_COLORS[p]) for p in POPS] + \
         [plt.Rectangle((0, 0), 1, 1, color=LOWQ_COLOR)]
    fig.legend(hp, [PLABEL.get(p, p) for p in POPS] + ["Low quality"], fontsize=FS - 1, frameon=False, ncol=5,
               loc="upper center", bbox_to_anchor=(0.5, 0.215), handlelength=0.8, handleheight=0.8, labelspacing=0.25,
               columnspacing=0.8, title="Cell population", title_fontsize=FS - 0.5)
    hd = [plt.Rectangle((0, 0), 1, 1, color=DOMAIN_COLORS[d]) for d in DOMAINS]
    fig.legend(hd, [DLABEL[d] for d in DOMAINS], fontsize=FS - 1, frameon=False, ncol=7, loc="upper center",
               bbox_to_anchor=(0.5, 0.075), handlelength=0.8, handleheight=0.8, columnspacing=0.8)
    fig.subplots_adjust(left=0.0, right=1.0, top=0.95, bottom=0.25, wspace=0.03, hspace=0.03)
    return fig


def contact_sheet(x, t):
    """All 48 sections coloured by domain, one row per PD status x region group, common scale, to choose 1F."""
    order, _ = ordered(t)
    ext = np.array([section_extent(x[x["code"] == c]) for c in order])
    half_w, half_h = ext[:, 0].max() / 2 * 1.02, ext[:, 1].max() / 2 * 1.02
    ncol = max(sum(t["group"] == g) for g in GROUPS)
    fig, axs = plt.subplots(4, ncol, figsize=(180 * MM, 4 * 22 * MM))
    for a in axs.ravel():
        a.set_axis_off()
    for i, g in enumerate(GROUPS):
        codes = [c for c in order if t.loc[c, "group"] == g]
        for j, c in enumerate(codes):
            d = x[x["code"] == c]
            draw_section(axs[i, j], d, d["domain"].map(DOMAIN_COLORS).values, half_w, half_h, s=0.03)
            axs[i, j].set_title(f"{c}  {t.loc[c, 'n_cells'] / 1000:.0f}k", fontsize=FS - 1, pad=1)
        axs[i, 0].text(-0.08, 0.5, f"{g[0]}\n{g[1]}", transform=axs[i, 0].transAxes, ha="right", va="center",
                       fontsize=FS)
    domain_legend(fig, (0.5, 0.02), ncol=7)
    fig.subplots_adjust(left=0.06, right=0.995, top=0.97, bottom=0.05, wspace=0.03, hspace=0.15)
    return fig


def main():
    apply_style()
    x = load()
    t = sample_table(x); t.drop(columns="group").to_csv(OUT / "fig1g_domain_pct_per_sample.csv")
    ct = domain_pop(x); ct.to_csv(OUT / "fig1h_cells_domain_x_population.csv")
    print("overall % per domain:", (100 * x["domain"].value_counts(normalize=True)).round(1).to_dict())
    for name, f in [("F52_fig1g_A_original", fig1g_A), ("F52_fig1g_B_grouped", fig1g_B),
                    ("F52_fig1g_C_per_domain", fig1g_C), ("F52_fig1g_D_heatmap", fig1g_D)]:
        fig = f(t); save_figure(fig, FIGDIR / name); plt.close(fig)
    for name, f in [("F53_fig1h_A_stacked", fig1h_A), ("F53_fig1h_B_enrichment", fig1h_B)]:
        fig = f(ct); save_figure(fig, FIGDIR / name); plt.close(fig)
    picks, r = pick_samples(t)
    print("1F samples:", picks)
    print(r[r["rank_in_group"] <= 3][["condition", "Region", "n_cells", "eligible", "l1_to_group_median",
                                      "rank_in_group"]].to_string())
    fig = fig1f(x, t, picks); save_figure(fig, FIGDIR / "F54_fig1f_spatial", dpi=600, bbox_inches=None)   # exactly 91 x 70 mm; plt.close(fig)
    fig = contact_sheet(x, t); save_figure(fig, FIGDIR / "F54_fig1f_all_sections_domains", dpi=400); plt.close(fig)


if __name__ == "__main__":
    main()
