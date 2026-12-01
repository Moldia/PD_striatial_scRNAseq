"""27. Spatial multipanel figure for R1.7: whole-section maps and ROIs of glial subtypes and marker genes (candidate sets).

Layout (as specified in the Response document): each sample occupies two rows, the first a map of the whole section with
the ROI boxed, the second the ROI. Columns: cell class (population colours of Fig. 1C), microglia subtypes, astrocyte
subtypes, and marker genes (astrocyte markers shown on astrocytes, microglia markers on microglia, other cells grey).
Six samples per figure; every row is labelled with the anonymised sample code (donor code + region letter, as in the
manuscript tables), condition, region and spatial donor group.

Inputs: results/27_spatial_multipanel/{cells.parquet, expr_glia.npz, replicates.csv} from 27a_spatial_prepare.py.

Choices made by rule, not by eye (so alternatives can be generated cheaply and the choice can be defended):
* samples: within each (spatial donor group, condition, region) the replicate whose glial subtype composition (astrocyte and
  microglia fractions) is closest (cosine) to the mean of its donor group is ranked first; replicates with < MIN_ASTRO
  astrocytes, < MIN_MICRO microglia or similarity < MIN_SIM and the 'ND' donors are excluded; one replicate per donor in a figure.
* ROI: the ROI_UM x ROI_UM window with the most astrocytes + microglia among windows that lie inside the tissue (>= 90 % of
  100-um bins hold a cell) and in striatal grey matter (>= 90 % of cells).
* genes: for each key subtype (A0, AR1, AR2, MH, MH_HSP, DAM) the genes with the highest AUROC against the other subtypes
  of the same lineage in this Xenium object (detected in >= 25 % of its cells); marker_ranking.csv lists the top 25 (ubiquitous and mitochondrial genes, and genes detected
  in < 15 % more of the subtype's cells than of the other subtypes, are excluded).

Outputs: results/27_spatial_multipanel/{marker_ranking.csv, selection_summary.csv, group_composition.csv} and
figures/27_spatial_multipanel/<set>.pdf/.png (editable text, Arial).

Usage: python 27_spatial_multipanel.py [--rank-only]
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy.stats import rankdata
from pathlib import Path

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, ANON_DONOR_IDS  # noqa: E402
from style import (apply_style, save_figure, SUBTYPE_COLORS, POPULATION_COLORS, SPATIAL_GROUP_COLORS,  # noqa: E402
                   CONDITION_COLORS, INK, MUTED)

IN = RESULTS / "27_spatial_multipanel"
OUT = IN
FIG = FIGURES / "27_spatial_multipanel"

ASTRO = ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"]
MICRO = ["MH", "MH_HSP", "M1", "DAM"]
# M1 has no illustrative positive marker in the 366-gene panel (its top genes are neuronal/astrocytic spillover and no curated
# snRNA marker separates it from MH/DAM), so DAM takes its marker slot; M1 stays in the subtype map.
KEY = {"Astrocytes": ["A0", "AR1", "AR2"], "Microglia": ["MH", "MH_HSP", "DAM"]}
GROUPS = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]
GROUP_COLOR = {"Homeostatic 1": SPATIAL_GROUP_COLORS["Homeostatic (leiden 1)"],   # #E0A458 (leiden 0 in 5_0, cell 39)
               "Homeostatic 2": SPATIAL_GROUP_COLORS["Homeostatic (leiden 2)"],   # #FFDBB5
               "Reactive": SPATIAL_GROUP_COLORS["Reactive"], "UPR-high": SPATIAL_GROUP_COLORS["UPR-high"]}
BG, BG_ZERO = "#ececec", "#c6c6c6"
UNCOLORED = {"Low quality", "Missegmented"}      # grey in the cell-class panel
ROI_UM, BIN_UM = 1500.0, 100.0
MIN_ASTRO, MIN_MICRO, MIN_SIM = 1500, 500, 0.75
# YlGnBu from 0.12 so that the lowest expressing cells stay visible on white; zero-expression glia are grey (BG_ZERO)
CMAP_GENE = LinearSegmentedColormap.from_list("ylgnbu_trunc", plt.get_cmap("YlGnBu")(np.linspace(0.12, 1.0, 256)))
rng = np.random.default_rng(0)

# curated snRNA markers (Juanma's annotation notebooks); used only to flag overlap in marker_ranking.csv
CURATED = {"CABLES1", "ARHGAP24", "RERG", "CACNA1A", "CRYAB", "FTL", "FTH1", "HSPA4L", "COX7C", "PRDX1", "CHI3L1", "SOD2",
           "NRP1", "NRP2", "FN1", "RGS6", "CDH23", "LGR6", "LUZP2", "PEBP4", "CD44", "RYR3", "KAZN", "AQP1", "KCNQ5",
           "ADAMTSL3", "CCDC85A", "FOS", "DGKB", "LRAT", "NCKAP5", "CX3CR1", "SYNDIG1", "RASGEF1C", "KCNIP1", "NAALADL2",
           "FRMD4A", "FOXP2", "NLRP1", "HSP90AA1", "HSPH1", "CHORDC1", "HSPA1A", "HSPB1", "HSPA1B", "TMEM163", "SLC11A1",
           "BCL6", "SPP1", "LIMK2", "PVT1", "CD14", "APOE", "C1QB", "EIF1", "ATP5F1E", "C1QA", "HLA-DRA", "CD163", "F13A1",
           "MCTP1", "VAV3", "MRC1", "SELENOP"}

UBIQUITOUS = {"GAPDH", "UBC", "CALM2", "CALM1", "ACTB", "B2M", "TMSB4X", "EEF1A1", "FTL", "FTH1", "EIF1"}

# ---- candidate figures: samples are (group, condition, region or None, rank) selectors; genes use the rank-th marker ----
SETS = {
    "A_one_per_group_best":     dict(samples=[("Homeostatic 1", "Control", None, 0), ("Homeostatic 2", "Control", None, 0),
                                              ("Homeostatic 1", "PD", None, 0), ("Reactive", "PD", None, 0),
                                              ("UPR-high", "PD", None, 0), ("Homeostatic 2", "PD", None, 0)], gene_rank=0),
    "B_caudate_only":           dict(samples=[("Homeostatic 1", "Control", "Caudate", 0), ("Homeostatic 2", "Control", "Caudate", 0),
                                              ("Homeostatic 1", "PD", "Caudate", 0), ("Reactive", "PD", "Caudate", 0),
                                              ("UPR-high", "PD", "Caudate", 0), ("Homeostatic 2", "PD", "Caudate", 0)], gene_rank=1),
    # no Homeostatic 1 PD putamen replicate qualifies (A2P: 127 microglia; D4P: atypical composition), so the control of the
    # UPR-high group takes that slot
    "C_putamen_only":           dict(samples=[("Homeostatic 1", "Control", "Putamen", 0), ("Homeostatic 2", "Control", "Putamen", 0),
                                              ("UPR-high", "Control", "Putamen", 0), ("Homeostatic 2", "PD", "Putamen", 0),
                                              ("Reactive", "PD", "Putamen", 0), ("UPR-high", "PD", "Putamen", 0)], gene_rank=2),
    "D_alternates_of_A":        dict(samples=[("Homeostatic 1", "Control", None, 1), ("Homeostatic 2", "Control", None, 1),
                                              ("Homeostatic 1", "PD", None, 1), ("Reactive", "PD", None, 1),
                                              ("UPR-high", "PD", None, 1), ("Homeostatic 2", "PD", None, 1)], gene_rank=0),
    "E_three_controls_three_PD": dict(samples=[("Homeostatic 1", "Control", None, 0), ("Homeostatic 2", "Control", None, 0),
                                               ("UPR-high", "Control", None, 0), ("Homeostatic 1", "PD", None, 0),
                                               ("Reactive", "PD", None, 2), ("UPR-high", "PD", None, 2)], gene_rank=1),
}


# ---------------------------------------------------------------------------------------------------------------------
def load():
    cells = pd.read_parquet(IN / "cells.parquet")
    z = np.load(IN / "expr_glia.npz", allow_pickle=True)
    rep = pd.read_csv(IN / "replicates.csv", index_col=0)
    return cells, z["expr"], list(z["genes"]), z["cell_idx"], rep


def rank_markers(cells, expr, genes, cell_idx, n_cap=15000):
    """AUROC of each gene for each key subtype vs the other subtypes of the same lineage (all samples, glial cells)."""
    g = cells.iloc[cell_idx]
    rows = []
    for lineage, subs in [("Astrocytes", ASTRO), ("Microglia", MICRO)]:
        sel = np.where((g["population"] == lineage).values & g["subtype"].isin(subs).values)[0]
        lab = g["subtype"].values[sel]
        for sub in KEY[lineage]:
            i_in = sel[lab == sub]
            i_out = sel[lab != sub]
            i_in = rng.choice(i_in, min(n_cap, len(i_in)), replace=False)
            i_out = rng.choice(i_out, min(2 * n_cap, len(i_out)), replace=False)
            A = np.vstack([expr[i_in], expr[i_out]]).astype("float32")
            r = rankdata(A, axis=0)
            n1, n0 = len(i_in), len(i_out)
            auc = (r[:n1].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0)
            fin, fout = (A[:n1] > 0).mean(0), (A[n1:] > 0).mean(0)
            min_, mout = A[:n1].mean(0), A[n1:].mean(0)
            df = pd.DataFrame({"subtype": sub, "lineage": lineage, "gene": genes, "auroc": auc, "frac_in": fin, "frac_out": fout,
                               "mean_in": min_, "mean_out": mout, "n_cells": n1})
            df = df[(df.frac_in >= 0.25) & (df.frac_in - df.frac_out >= 0.15) & (df.mean_in - df.mean_out >= 0.1)]
            df = df[~df.gene.str.startswith(("MT-", "RPL", "RPS")) & ~df.gene.isin(UBIQUITOUS)].sort_values("auroc", ascending=False)
            df["rank"] = np.arange(len(df))
            df["in_snrna_curated"] = df["gene"].isin(CURATED)
            rows.append(df.head(25))
    out = pd.concat(rows)
    out.to_csv(OUT / "marker_ranking.csv", index=False)
    return out


def group_composition(cells, rep):
    """Subtype composition per replicate (fractions within lineage) and the group centroid used to rank samples."""
    c = cells[cells.in_glia]
    tabs = []
    for lineage, subs in [("Astrocytes", ASTRO), ("Microglia", MICRO)]:
        t = c[(c.population == lineage) & c.subtype.isin(subs)].groupby(["replicate", "subtype"]).size().unstack(fill_value=0)
        tabs.append(t.reindex(columns=subs, fill_value=0))
    cnt = pd.concat(tabs, axis=1)
    cnt["n_astro"], cnt["n_micro"] = cnt[ASTRO].sum(1), cnt[MICRO].sum(1)
    frac = pd.concat([cnt[ASTRO].div(cnt["n_astro"], axis=0), cnt[MICRO].div(cnt["n_micro"], axis=0)], axis=1)
    df = rep.join(cnt[["n_astro", "n_micro"]]).join(frac)
    df = df[df["cohort_group"].isin(["PD", "CTRL"])].copy()
    cent = df.groupby("spatial_group")[ASTRO + MICRO].mean()
    comp = df[ASTRO + MICRO].values
    cn = cent.loc[df["spatial_group"]].values
    df["similarity_to_group"] = (comp * cn).sum(1) / (np.linalg.norm(comp, axis=1) * np.linalg.norm(cn, axis=1))
    cent.round(3).to_csv(OUT / "group_composition.csv")
    return df


def pick_samples(df, selectors):
    chosen, donors = [], set()
    for grp, cond, region, k in selectors:
        d = df[(df.spatial_group == grp) & (df.condition == cond) & (df.n_astro >= MIN_ASTRO) & (df.n_micro >= MIN_MICRO) & (df.similarity_to_group >= MIN_SIM)]
        if region:
            d = d[d.region == region]
        d = d[~d["sample"].isin(donors)].sort_values("similarity_to_group", ascending=False)
        if len(d) <= k:
            raise ValueError(f"no replicate for {grp}/{cond}/{region}/rank {k}")
        r = d.index[k]
        chosen.append(r)
        donors.add(d.loc[r, "sample"])
    return chosen


def choose_roi(c):
    """Window with most astrocytes + microglia inside the tissue and the striatal grey matter (integral image on 50-um bins)."""
    x, y = c.x.values, c.y.values
    x0, y0 = x.min(), y.min()
    nx, ny = int((x.max() - x0) // BIN_UM) + 1, int((y.max() - y0) // BIN_UM) + 1
    bx, by = ((x - x0) // BIN_UM).astype(int), ((y - y0) // BIN_UM).astype(int)

    def grid(mask):
        h = np.zeros((nx, ny))
        np.add.at(h, (bx[mask], by[mask]), 1)
        return h

    def integral(h):
        s = np.zeros((nx + 1, ny + 1))
        s[1:, 1:] = h.cumsum(0).cumsum(1)
        return s

    gl = (c.population.isin(["Astrocytes", "Microglia"])).values
    S_all, S_gl = integral(grid(np.ones(len(c), bool))), integral(grid(gl))
    S_gm = integral(grid((c.domain == "Striatal grey matter").values))
    S_occ = integral((grid(np.ones(len(c), bool)) >= 1).astype(float))
    w = int(round(ROI_UM / BIN_UM))
    if nx < w or ny < w:
        raise ValueError("section smaller than the ROI")

    def win(S):
        return S[w:, w:] - S[:-w, w:] - S[w:, :-w] + S[:-w, :-w]

    occ, gl_n, gm, tot = win(S_occ) / w ** 2, win(S_gl), win(S_gm), win(S_all)
    score = None
    for occ_min, gm_min in [(0.9, 0.9), (0.85, 0.8), (0.8, 0.7)]:      # relax stepwise; report if a section needs it
        ok = (occ >= occ_min) & (gm >= gm_min * np.maximum(tot, 1))
        if ok.any():
            score = np.where(ok, gl_n, -1)
            break
    if score is None:
        raise ValueError("no ROI window inside the tissue and the striatal grey matter")
    i, j = np.unravel_index(np.argmax(score), score.shape)
    return x0 + i * BIN_UM, y0 + j * BIN_UM, x0 + (i + w) * BIN_UM, y0 + (j + w) * BIN_UM


# ---------------------------------------------------------------------------------------------------------------------
def pick_genes(rank, gene_rank):
    """One gene per key subtype: the gene at position gene_rank of its list, skipping genes already used."""
    out = {}
    for lineage in ["Astrocytes", "Microglia"]:
        used = []                       # the same gene may mark a subtype in each lineage (e.g. HSPA1A: AR1 and MH_HSP)
        for sub in KEY[lineage]:
            lst = [g for g in rank[rank.subtype == sub].sort_values("rank").gene if g not in used]
            gname = lst[min(gene_rank, len(lst) - 1)]
            used.append(gname)
            out[sub] = gname
    return out


def anon_label(rep, meta):
    """Anonymised replicate label as in the manuscript tables: donor code + region letter (e.g. C3C)."""
    return ANON_DONOR_IDS[str(meta["sample"])] + rep[-1]


def panel_axes(fig, gs_cell, lim):
    ax = fig.add_subplot(gs_cell)
    ax.set_xlim(lim[0], lim[1])
    ax.set_ylim(lim[3], lim[2])           # image orientation (y down)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def draw_set(name, spec, cells, expr, genes, cell_idx, df, rank):
    reps = pick_samples(df, spec["samples"])
    gene_of = pick_genes(rank, spec["gene_rank"])
    gene_cols = [(gene_of[s], s, "Astrocytes" if s in KEY["Astrocytes"] else "Microglia") for lineage in KEY for s in KEY[lineage]]
    pos_in_expr = np.full(len(cells), -1, dtype=np.int64)
    pos_in_expr[cell_idx] = np.arange(len(cell_idx))
    gidx = {g: i for i, g in enumerate(genes)}
    sub = cells[cells.replicate.isin(reps)]
    vmax = {}
    for gname, _, lineage in gene_cols:
        m = (sub.population == lineage).values
        v = expr[pos_in_expr[np.where(cells.replicate.isin(reps).values)[0][m]], gidx[gname]].astype("float32")
        vmax[gname] = max(float(np.percentile(v, 99)), 0.5)

    ncol = 3 + len(gene_cols)
    nrow = 2 * len(reps)
    cw = 1.75
    fig = plt.figure(figsize=(1.5 + cw * ncol, 1.0 + cw * nrow + 1.9))
    gs = fig.add_gridspec(nrow + 2, ncol + 1, width_ratios=[0.8] + [1] * ncol, height_ratios=[0.4] + [1] * nrow + [1.2],
                          wspace=0.04, hspace=0.04, left=0.02, right=0.99, top=0.985, bottom=0.01)
    heads = ["Cell class", "Microglia subtypes", "Astrocyte subtypes"] + [g for g, _, _ in gene_cols]
    for j, h in enumerate(heads):
        ax = fig.add_subplot(gs[0, 1 + j]); ax.axis("off")
        ax.text(0.5, 0.35 if j >= 3 else 0.0, h, ha="center", va="bottom", fontsize=11, fontweight="bold" if j < 3 else "normal",
                fontstyle="italic" if j >= 3 else "normal", color=INK)
        if j >= 3:
            ax.text(0.5, 0.3, f"{gene_cols[j - 3][1]} marker", ha="center", va="top", fontsize=8, color=MUTED)

    summary = []
    for r_i, rep in enumerate(reps):
        c = cells[cells.replicate == rep]
        meta = df.loc[rep]
        roi = choose_roi(c)
        span = max(c.x.max() - c.x.min(), c.y.max() - c.y.min()) * 1.02
        cx, cy = (c.x.max() + c.x.min()) / 2, (c.y.max() + c.y.min()) / 2
        lim_w = (cx - span / 2, cx + span / 2, cy - span / 2, cy + span / 2)
        lim_r = (roi[0], roi[2], roi[1], roi[3])
        ep = pos_in_expr[np.where((cells.replicate == rep).values)[0]]
        summary.append(dict(set=name, replicate=rep, label=anon_label(rep, meta), sample=meta["sample"], condition=meta.condition, region=meta.region,
                            spatial_group=meta.spatial_group, n_astro=int(meta.n_astro), n_micro=int(meta.n_micro),
                            similarity_to_group=round(float(meta.similarity_to_group), 3),
                            roi_x0=roi[0], roi_y0=roi[1], roi_x1=roi[2], roi_y1=roi[3], genes=",".join(g for g, _, _ in gene_cols)))
        for k, (lim, s_bg, s_fg) in enumerate([(lim_w, 0.2, 1.6), (lim_r, 3.0, 9.0)]):
            row = 1 + 2 * r_i + k
            inwin = (c.x.values >= lim[0]) & (c.x.values <= lim[1]) & (c.y.values >= lim[2]) & (c.y.values <= lim[3])
            cc, epw = c[inwin], ep[inwin]
            order = rng.permutation(len(cc))
            cc, epw = cc.iloc[order], epw[order]
            # label column
            ax = fig.add_subplot(gs[row, 0]); ax.axis("off")
            if k == 0:
                ax.text(1.0, 0.78, anon_label(rep, meta), ha="right", va="center", fontsize=12, fontweight="bold", color=INK, transform=ax.transAxes)
                ax.text(1.0, 0.56, f"{meta.condition} · {meta.region}", ha="right", va="center", fontsize=9, color=INK,
                        transform=ax.transAxes)
                ax.add_patch(Rectangle((0.28, 0.2), 0.72, 0.18, transform=ax.transAxes, facecolor=GROUP_COLOR[meta.spatial_group],
                                       edgecolor="none"))
                ax.text(0.64, 0.29, meta.spatial_group, ha="center", va="center", fontsize=8.5, color=INK, transform=ax.transAxes)
            else:
                ax.text(1.0, 0.5, "ROI", ha="right", va="center", fontsize=9, color=MUTED, transform=ax.transAxes)
            # panel 1: cell class (population colours)
            ax = panel_axes(fig, gs[row, 1], lim_w if k == 0 else lim_r)
            col = cc.population.map(lambda p: BG if p in UNCOLORED else POPULATION_COLORS.get(p, BG)).values
            ax.scatter(cc.x, cc.y, s=s_fg if k else 1.0, c=col, linewidths=0, rasterized=True)
            # panels 2-3: subtypes of one lineage on a grey background
            for j, (lineage, subs) in enumerate([("Microglia", MICRO), ("Astrocytes", ASTRO)]):
                ax = panel_axes(fig, gs[row, 2 + j], lim_w if k == 0 else lim_r)
                ax.scatter(cc.x, cc.y, s=s_bg, c=BG, linewidths=0, rasterized=True)
                m = ((cc.population == lineage) & cc.subtype.isin(subs)).values
                ax.scatter(cc.x[m], cc.y[m], s=s_fg, c=cc.subtype[m].map(SUBTYPE_COLORS).values, linewidths=0, rasterized=True)
            # gene panels
            for j, (gname, sname, lineage) in enumerate(gene_cols):
                ax = panel_axes(fig, gs[row, 4 + j], lim_w if k == 0 else lim_r)
                ax.scatter(cc.x, cc.y, s=s_bg, c=BG, linewidths=0, rasterized=True)
                m = (cc.population == lineage).values
                v = expr[epw[m], gidx[gname]].astype("float32")
                z = v <= 0
                ax.scatter(cc.x[m][z], cc.y[m][z], s=s_fg, c=BG_ZERO, linewidths=0, rasterized=True)
                o2 = np.argsort(v[~z])
                ax.scatter(cc.x[m][~z].values[o2], cc.y[m][~z].values[o2], s=s_fg, c=v[~z][o2], cmap=CMAP_GENE,
                           norm=Normalize(0, vmax[gname]), linewidths=0, rasterized=True)
            if k == 0:       # ROI box on the whole-section panels
                for j in range(ncol):
                    axb = fig.axes[-ncol + j]
                    axb.add_patch(Rectangle((roi[0], roi[1]), roi[2] - roi[0], roi[3] - roi[1], fill=False, edgecolor=INK, lw=0.9))

    # legends and colour bars
    ax = fig.add_subplot(gs[-1, 1]); ax.axis("off")
    pops = [p for p in POPULATION_COLORS if p in set(cells.population)]
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=POPULATION_COLORS[p], label=p, markersize=6) for p in pops],
              loc="upper center", frameon=False, fontsize=7.5, ncol=2, title="Cell class", title_fontsize=8.5)
    for j, (title, subs) in enumerate([("Microglia", MICRO), ("Astrocytes", ASTRO)]):
        ax = fig.add_subplot(gs[-1, 2 + j]); ax.axis("off")
        ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SUBTYPE_COLORS[s], label=s, markersize=6) for s in subs],
                  loc="upper center", frameon=False, fontsize=7.5, ncol=2, title=title, title_fontsize=8.5)
    for j, (gname, _, _) in enumerate(gene_cols):
        ax = fig.add_subplot(gs[-1, 4 + j]); ax.axis("off")
        cax = ax.inset_axes([0.15, 0.78, 0.7, 0.08])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0, vmax[gname]), cmap=CMAP_GENE), cax=cax, orientation="horizontal")
        cb.ax.tick_params(labelsize=7, length=2); cb.set_ticks([0, round(vmax[gname], 1)])
        cb.outline.set_linewidth(0.4)
        ax.text(0.5, 0.58, "log-norm. expression", ha="center", va="top", fontsize=7, color=MUTED, transform=ax.transAxes)
    save_figure(fig, FIG / name)
    plt.close(fig)
    return pd.DataFrame(summary)


def main():
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    cells, expr, genes, cell_idx, rep = load()
    rank = rank_markers(cells, expr, genes, cell_idx)
    print(rank.groupby("subtype").head(12)[["subtype", "rank", "gene", "auroc", "frac_in", "frac_out", "in_snrna_curated"]].to_string())
    df = group_composition(cells, rep)
    print(pd.read_csv(OUT / "group_composition.csv", index_col=0))
    if "--rank-only" in sys.argv:
        return
    summ = []
    for name, spec in SETS.items():
        print("drawing", name, flush=True)
        try:
            summ.append(draw_set(name, spec, cells, expr, genes, cell_idx, df, rank))
        except ValueError as e:
            print("SKIPPED", name, e, flush=True)
    pd.concat(summ).to_csv(OUT / "selection_summary.csv", index=False)


if __name__ == "__main__":
    main()
