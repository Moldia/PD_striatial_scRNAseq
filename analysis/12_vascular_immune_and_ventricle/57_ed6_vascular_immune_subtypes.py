"""57. ED6 A-D redrawn: vascular and lymphocyte subtypes (UMAP, marker dot plot, abundance by region and condition).

Replaces the old ED4 A-D panels (UMAP + marker heatmap + pooled proportion bars). Current annotation of the snRNA glia object:
  vascular = Vascular population (Endothelial, Pericytes, VLMCs) + Fibroblasts population (shown together, as in the old
  panel; VSMCs are not a label in the current annotation);  lymphocytes = B_cells, CD4_TM, CD8_TRME, CD8_TRMM, NK_cells.
UMAP: per panel, log-normalised counts, 2,000 HVGs, 30 PCs, Harmony on Batch, 15 neighbours.
Markers: canonical genes per subtype, filled to 5 (first 3 plotted) with the top Wilcoxon markers (log2FC > 1, expressed in >= 25% of the subtype,
  no MT/ribosomal/lncRNA-like names); dot colour = mean scaled expression (z across the panel's nuclei, clipped to +-2),
  dot size = fraction of nuclei with counts > 0 (as in script 51).
Abundance: per donor x region unit with >= MIN_CELLS nuclei, subtype share of the Vascular population (Endothelial, Pericytes,
  VLMCs; as in script 08 and the manuscript text, fibroblasts excluded; the version with fibroblasts in the denominator is kept in
  tests_with_fibroblasts_in_denominator.csv) or of all lymphocytes; box plots (centre line =
  median, box = 25th-75th percentiles, whiskers = most extreme units within 1.5 x IQR; the journal does not accept bar
  graphs, changed 2026-12-01), points = units. Test: CLR (pseudocount 0.5) PD vs control, Mann-Whitney U per region, BH within panel x region
  (the scheme of script 08). * q < 0.05.
Outputs: results/57_ed6/{umap_<panel>,markers_<panel>,unit_props_<panel>,tests,rank_genes_<panel>}.csv,
         figures/57_ed6/F63_ed6_vascular_subtypes, F64_ed6_lymphocyte_subtypes. `--plot` redraws from the CSVs.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import FIGURES, RESULTS, GLIA_H5AD, bh  # noqa: E402
from style import apply_style, save_figure, SUBTYPE_COLORS, CONDITION_COLORS, CMAP_DIV, INK, MUTED  # noqa: E402

OUT = RESULTS / "57_ed6"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "57_ed6"; FIG.mkdir(parents=True, exist_ok=True)
PANELS = {
    "vascular": dict(pops=["Vascular", "Fibroblasts"], title="Vascular cells", umap_title="Vascular cells + fibroblasts", min_cells=20, stem="F63_ed6_vascular_subtypes",
                     order=["Endothelial", "Pericytes", "VLMCs", "Fibroblasts"], abund=["Endothelial", "Pericytes", "VLMCs"],
                     abund_pops=["Vascular"], abund_label="% of vascular cells",
                     canon={"Endothelial": ["CLDN5", "FLT1", "ABCB1"], "Pericytes": ["PDGFRB", "RGS5", "KCNJ8"],
                            "VLMCs": ["SLC6A13", "CEMIP"], "Fibroblasts": ["DCN", "LAMA2"]}),
    "lymphocytes": dict(pops=["Lymphocytes"], title="Lymphocytes", umap_title="Lymphocytes", min_cells=10, stem="F64_ed6_lymphocyte_subtypes",
                        order=["CD4_TM", "CD8_TRME", "CD8_TRMM", "B_cells", "NK_cells"], abund_label="% of lymphocytes",
                        canon={"CD4_TM": ["IL7R", "CD4"], "CD8_TRME": ["CD8A", "GZMK"], "CD8_TRMM": ["CD8A", "ITGA1"],
                               "B_cells": ["MS4A1", "BANK1"], "NK_cells": ["NKG7", "GNLY"]}),
}
LABEL = {"CD4_TM": "CD4 TM", "CD8_TRME": "CD8 TRME", "CD8_TRMM": "CD8 TRMM", "B_cells": "B cells", "NK_cells": "NK cells"}
REGIONS = ["Putamen", "Caudate"]
N_GENES, N_SHOW, VLIM, SIZE_MAX, PSEUDO = 5, 3, 2.0, 24, 0.5
PANEL_MM = (88, 73)   # ED6 D/E slots (width, height)
BAD = re.compile(r"^(MT-|RP[SL]\d|LINC|LOC|ENSG|A[CLP]\d{6}|Z\d{5})|-AS\d|\.\d")


# ---------------------------------------------------------------------------------------------------------------------
def compute():
    import anndata as ad
    import scanpy as sc
    from common import glia_counts, load_cell_obs
    obs = load_cell_obs()
    a_all = ad.read_h5ad(GLIA_H5AD, backed="r")
    tests = []
    for key, P in PANELS.items():
        m = a_all.obs["population"].astype(str).isin(P["pops"]).values
        a = a_all[m].to_memory()
        a = a[a.obs["subpopulations"].astype(str).isin(P["order"]).values].copy()
        a.X = glia_counts(a)
        a.obs["unit"] = a.obs["Subject"].astype(str) + "_" + a.obs["Region"].astype(str)
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        a.raw = a
        lab = a.obs["subpopulations"].astype(str)
        # markers ------------------------------------------------------------------------------------------------
        sc.tl.rank_genes_groups(a, "subpopulations", groups=P["order"], method="wilcoxon", pts=True)
        rg = []
        for s in P["order"]:
            d = sc.get.rank_genes_groups_df(a, s); d["subtype"] = s; rg.append(d)
        rg = pd.concat(rg); rg.to_csv(OUT / f"rank_genes_{key}.csv", index=False)
        used, blocks = set(), {}
        for s in P["order"]:
            g = [x for x in P["canon"][s] if x in a.var_names and x not in used]
            d = rg[(rg.subtype == s) & (rg.logfoldchanges > 1) & (rg.pct_nz_group >= 0.25)].sort_values("scores", ascending=False)
            for x in d.names:
                if len(g) >= N_GENES:
                    break
                if x not in used and x not in g and not BAD.search(x):
                    g.append(x)
            used.update(g); blocks[s] = g
        genes = [x for s in P["order"] for x in blocks[s]]
        sub = a[:, genes].copy()
        X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
        frac = pd.DataFrame({s: (X[lab.values == s] > 0).mean(0) for s in P["order"]}, index=genes)
        Z = (X - X.mean(0)) / X.std(0).clip(1e-9)
        mean = pd.DataFrame({s: Z[lab.values == s].mean(0) for s in P["order"]}, index=genes)
        mk = mean.add_suffix("__mean_scaled").join(frac.add_suffix("__frac_expr"))
        mk["block"] = [s for s in P["order"] for _ in blocks[s]]
        mk.to_csv(OUT / f"markers_{key}.csv")
        # UMAP ---------------------------------------------------------------------------------------------------
        sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
        b = a[:, a.var.highly_variable].copy()
        sc.pp.scale(b, max_value=10); sc.tl.pca(b, n_comps=30)
        b.obs["Batch"] = b.obs["Batch"].astype(str).astype("category")
        import harmonypy
        Zh = np.asarray(harmonypy.run_harmony(b.obsm["X_pca"], b.obs, "Batch", max_iter_harmony=20).Z_corr)
        b.obsm["X_pca_harmony"] = Zh if Zh.shape[0] == b.n_obs else Zh.T
        sc.pp.neighbors(b, n_neighbors=15, use_rep="X_pca_harmony"); sc.tl.umap(b, random_state=0)
        pd.DataFrame(b.obsm["X_umap"], index=b.obs_names, columns=["UMAP1", "UMAP2"]).assign(
            subtype=lab.values, Condition=b.obs["Condition"].astype(str).values).to_csv(OUT / f"umap_{key}.csv")
        # abundance ----------------------------------------------------------------------------------------------
        ab = P.get("abund", P["order"])
        o = obs[obs.population.isin(P.get("abund_pops", P["pops"])) & obs.subpopulations.isin(ab)]
        cnt = pd.crosstab(o.unit, o.subpopulations).reindex(columns=ab, fill_value=0)
        cnt = cnt[cnt.sum(1) >= P["min_cells"]]
        um = obs.drop_duplicates("unit").set_index("unit")[["Subject", "Region", "Condition"]]
        prop = cnt.div(cnt.sum(1), axis=0)
        lg = np.log(cnt + PSEUDO); clr = lg.sub(lg.mean(1), axis=0)
        up = prop.add_prefix("prop__").join(cnt.add_prefix("n__")).join(um)
        up["n_panel"] = cnt.sum(1)
        up.to_csv(OUT / f"unit_props_{key}.csv")
        rows = []
        for r in REGIONS:
            idx = um.index.intersection(cnt.index)[um.loc[um.index.intersection(cnt.index), "Region"] == r]
            cond = um.loc[idx, "Condition"]
            for s in ab:
                x, y = clr.loc[idx][cond == "PD"][s], clr.loc[idx][cond == "Control"][s]
                rows.append(dict(panel=key, subtype=s, region=r, n_pd=len(x), n_ctrl=len(y),
                                 mean_prop_pd=prop.loc[x.index, s].mean(), mean_prop_ctrl=prop.loc[y.index, s].mean(),
                                 clr_diff=x.mean() - y.mean(), p_mwu=stats.mannwhitneyu(x, y).pvalue))
        t = pd.DataFrame(rows)
        t["q_bh_panel_region"] = t.groupby("region").p_mwu.transform(lambda p: bh(p.values))
        tests.append(t)
        print(key, "nuclei:", lab.value_counts().to_dict(), "units:", len(cnt), flush=True)
    pd.concat(tests).to_csv(OUT / "tests.csv", index=False)


# ---------------------------------------------------------------------------------------------------------------------
def draw(key):
    """Fixed 88 x 73 mm panel (half-width ED slot): dot plot across the top, UMAP + abundance by region below."""
    P = PANELS[key]; order = P["order"]; k = len(order)
    ab = P.get("abund", order); ka = len(ab)
    um = pd.read_csv(OUT / f"umap_{key}.csv", index_col=0)
    mk = pd.read_csv(OUT / f"markers_{key}.csv", index_col=0)
    mk = mk.groupby("block", sort=False).head(N_SHOW)   # canonical genes first, then the top Wilcoxon markers
    up = pd.read_csv(OUT / f"unit_props_{key}.csv", index_col=0)
    t = pd.read_csv(OUT / "tests.csv"); t = t[t.panel == key]
    mean = mk.filter(like="__mean_scaled").rename(columns=lambda c: c.split("__")[0])[order]
    frac = mk.filter(like="__frac_expr").rename(columns=lambda c: c.split("__")[0])[order]
    genes = list(mk.index)
    W, H = PANEL_MM[0] / 25.4, PANEL_MM[1] / 25.4
    fig = plt.figure(figsize=(W, H))
    ax_ = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])   # inches from bottom left

    # dot plot (top): subtypes as rows
    lab_w, rh = 0.62, 0.15
    dpw = min(0.15 * len(genes), W - lab_w - 0.62)
    dh = k * rh; dy0 = H - 0.17 - dh
    ax = ax_(lab_w, dy0, dpw, dh)
    xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(k))
    sca = ax.scatter(xx.ravel(), yy.ravel(), s=frac.values.T.ravel() * SIZE_MAX, c=np.clip(mean.values.T, -VLIM, VLIM).ravel(),
                     cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, edgecolors=INK, linewidths=0.2)
    ax.set_yticks(range(k)); ax.set_yticklabels([LABEL.get(s, s) for s in order], fontsize=6)
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, fontstyle="italic", fontsize=5.5, rotation=90)
    ax.set_ylim(k - 0.5, -0.5); ax.set_xlim(-1.2, len(genes) - 0.5)
    for i, s in enumerate(order):
        ax.add_patch(plt.Rectangle((-1.15, i - 0.4), 0.5, 0.8, color=SUBTYPE_COLORS[s], clip_on=False, lw=0))
    j = 0
    for s in order[:-1]:
        j += int((mk.block == s).sum()); ax.axvline(j - 0.5, color="#bdbdbd", lw=0.4)
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"{P['umap_title']}: marker genes", fontsize=6.5, loc="left", pad=2)
    lx = lab_w + dpw + 0.12   # legends right of the dot plot
    cax = ax_(lx, dy0 + dh - 0.36, 0.06, 0.3)
    cb = fig.colorbar(sca, cax=cax, ticks=[-2, 0, 2])
    cb.ax.tick_params(labelsize=5, length=1.5, pad=1); cb.outline.set_linewidth(0.3)
    cb.set_label("Scaled expr.", fontsize=5, labelpad=1)
    hs = [Line2D([], [], marker="o", ls="", markerfacecolor="#d9d9d9", markeredgecolor=INK, markeredgewidth=0.2,
                 markersize=np.sqrt(f * SIZE_MAX)) for f in (0.25, 0.5, 1.0)]
    fig.legend(hs, ["25", "50", "100"], title="% nuclei", loc="upper left", bbox_to_anchor=((lx - 0.06) / W, (dy0 + dh - 0.42) / H),
               frameon=False, fontsize=5, title_fontsize=5, labelspacing=0.25, handletextpad=0.2, borderpad=0)

    # bottom row: UMAP, then abundance per region
    by0, bh_ = 0.33, dy0 - 0.62 - 0.33        # space for gene labels above and x labels below
    side = min(bh_ + 0.1, 1.15)
    ax = ax_(0.1, by0 - 0.05, side, side)
    um = um.sample(frac=1, random_state=0)
    ax.scatter(um.UMAP1, um.UMAP2, s=0.35 if len(um) > 3000 else 1.0, c=um.subtype.map(SUBTYPE_COLORS), lw=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("UMAP1", fontsize=5, labelpad=0); ax.set_ylabel("UMAP2", fontsize=5, labelpad=0)
    ax.set_title(f"n = {len(um):,} nuclei", fontsize=5.5, loc="left", pad=1)
    bl = 0.1 + side + 0.46                      # left edge of the first bar panel (room for subtype labels)
    gap = 0.08; bw = (W - bl - gap - 0.06) / 2
    rowh = min(bh_ / ka, 0.24); bhh = rowh * ka; byt = by0 + (bh_ - bhh)
    xmax = np.ceil(up.filter(like="prop__").max().max() * 100 / 25) * 25
    for ri, r in enumerate(REGIONS):
        ax = ax_(bl + ri * (bw + gap), byt, bw, bhh)
        d = up[up.Region == r]
        for i, s in enumerate(ab):
            for ci, (c, dy) in enumerate([("Control", -0.19), ("PD", 0.19)]):
                v = d.loc[d.Condition == c, f"prop__{s}"] * 100
                # box plot (journal policy: no bar graphs): median, IQR, whiskers 1.5 x IQR; all units as dots
                ax.boxplot([v.values], positions=[i + dy], widths=0.32, whis=1.5, showfliers=False, patch_artist=True,
                           vert=False, manage_ticks=False,
                           boxprops=dict(facecolor=CONDITION_COLORS[c], edgecolor=INK, linewidth=0.4),
                           medianprops=dict(color=INK, linewidth=0.7), whiskerprops=dict(color=INK, linewidth=0.4),
                           capprops=dict(color=INK, linewidth=0.4), zorder=1)
                jit = np.random.default_rng(i * 2 + ci).uniform(-0.1, 0.1, len(v))
                ax.scatter(v, i + dy + jit, s=0.8, color=INK, lw=0, alpha=0.7, zorder=2)
            q = t[(t.subtype == s) & (t.region == r)].q_bh_panel_region.iloc[0]
            if q < 0.05:
                ax.text(xmax * 0.99, i, "*", ha="right", va="center", fontsize=7)
        ax.set_ylim(ka - 0.5, -0.5); ax.set_xlim(0, xmax); ax.set_xticks(np.arange(0, xmax + 1, xmax / 2))
        ax.set_yticks(range(ka))
        ax.set_yticklabels([LABEL.get(s, s) for s in ab] if ri == 0 else [], fontsize=5.5)
        ax.tick_params(axis="y", length=0, pad=1); ax.tick_params(axis="x", labelsize=5, length=1.5, pad=1)
        ax.grid(axis="x", color="#e6e6e6", lw=0.4, zorder=0); ax.set_axisbelow(True)
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)
        for sp in ["left", "bottom"]:
            ax.spines[sp].set_linewidth(0.5)
        n_pd, n_c = (d.Condition == "PD").sum(), (d.Condition == "Control").sum()
        ax.set_title(r, fontsize=6, pad=1.5)
        ax.set_xlabel(f"{P['abund_label']}\nPD {n_pd}, ctrl {n_c}", fontsize=5, labelpad=1)
    fig.legend([Patch(color=CONDITION_COLORS[c]) for c in ["Control", "PD"]], ["Control", "PD"], loc="lower right",
               bbox_to_anchor=(1 - 0.04 / W, (byt + bhh + 0.12) / H), ncol=2, frameon=False, fontsize=5.5, handlelength=0.8,
               handleheight=0.6, columnspacing=0.5, handletextpad=0.25, borderpad=0)
    save_figure(fig, FIG / P["stem"], bbox_inches=None)   # keep the exact slot size
    plt.close(fig)


def main():
    if "--plot" not in sys.argv:
        compute()
    apply_style()
    for key in PANELS:
        draw(key)
    t = pd.read_csv(OUT / "tests.csv")
    print(t.round(4).to_string())


if __name__ == "__main__":
    main()
