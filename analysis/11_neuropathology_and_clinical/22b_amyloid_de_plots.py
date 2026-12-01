"""Plots and ranked-list enrichment for the amyloid DE of step 22 (limma-voom, regions pooled, donor blocking).

1. Volcano plot per cell type (model ALL: all donors with a recorded Thal phase, condition as covariate), top genes
   labelled; DEG counts at FDR < 0.05 / 0.1 and nominal p < 0.001 for both models.
2. Ranked-list enrichment (gseapy prerank on the moderated t-statistic, 1,000 permutations) against MSigDB Hallmark
   2020 (local Enrichr GMT cached in ~/.cache/gseapy) and the program modules (astrocytes m1/m22, microglia m9/m5).
Outputs results/20_amyloid/limma_top_genes.csv, limma_gsea_prerank.csv, figures/20_amyloid/F28_amyloid_volcano,
F29_amyloid_gsea
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, MODULES_SC
from style import apply_style, save_figure, INK, MUTED, GRID, CMAP_DIV, heatmap

OUT = RESULTS / "20_amyloid"; FIG = FIGURES / "20_amyloid"
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
HALLMARK = Path.home() / ".cache" / "gseapy" / "Enrichr.MSigDB_Hallmark_2020.gmt"
CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
UP, DOWN = "#b2182b", "#2166ac"


def gene_sets():
    gs = {}
    for line in open(HALLMARK):
        f = line.rstrip("\n").split("\t")
        gs["HALLMARK " + f[0]] = [g for g in f[2:] if g]
    for sub, n, lab in [("astrocytes", 1, "MODULE astro UPR m1"), ("astrocytes", 22, "MODULE astro Reactive m22"),
                        ("microglia", 9, "MODULE micro UPR m9"), ("microglia", 5, "MODULE micro Reactive m5")]:
        gs[lab] = pd.read_csv(MODULES_SC / sub / f"module{n}.csv")["Gene"].tolist()
    return gs


def main():
    d = pd.concat([pd.read_csv(f) for f in sorted((OUT / "limma").glob("*__amyloid_limma.csv"))])
    cnt = d.groupby(["celltype", "model"]).agg(n_genes=("gene", "size"), n_FDR05=("adj.P.Val", lambda x: int((x < 0.05).sum())),
                                               n_FDR10=("adj.P.Val", lambda x: int((x < 0.1).sum())),
                                               n_p001=("P.Value", lambda x: int((x < 0.001).sum())),
                                               n_samples=("n_samples", "first"), donors_pos=("n_donors_pos", "first"),
                                               donors_neg=("n_donors_neg", "first"), donor_corr=("donor_correlation", "first")).reset_index()
    cnt.to_csv(OUT / "limma_deg_counts.csv", index=False)
    print(cnt.to_string(), flush=True)
    top = d.sort_values("P.Value").groupby(["celltype", "model"]).head(30)
    top.to_csv(OUT / "limma_top_genes.csv", index=False)

    # volcano plots (model ALL)
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.4))
    fig.subplots_adjust(wspace=0.32)
    for ax, ct in zip(axes, CTS):
        x = d[(d.celltype == ct) & (d.model == "ALL")].copy()
        x["nl"] = -np.log10(x["P.Value"])
        hit = x["P.Value"] < 0.001
        ax.scatter(x.logFC[~hit], x.nl[~hit], s=3, c="#cfcfcf", rasterized=True, lw=0)
        ax.scatter(x.logFC[hit & (x.logFC > 0)], x.nl[hit & (x.logFC > 0)], s=9, c=UP, lw=0)
        ax.scatter(x.logFC[hit & (x.logFC < 0)], x.nl[hit & (x.logFC < 0)], s=9, c=DOWN, lw=0)
        lab = x[~x.gene.str.match(r"^(A[CLP]\d|LINC|U\d)")].nsmallest(10, "P.Value")
        # labels in two columns (down-regulated left, up-regulated right) with leader lines: no overlaps
        xmin, xmax = x.logFC.min(), x.logFC.max(); span = xmax - xmin
        ax.set_xlim(xmin - 0.45 * span, xmax + 0.45 * span)
        ytop = x.nl.max() * 1.02
        for side, sub in [("up", lab[lab.logFC > 0].sort_values("nl", ascending=False)),
                          ("down", lab[lab.logFC <= 0].sort_values("nl", ascending=False))]:
            xt = xmax + 0.12 * span if side == "up" else xmin - 0.12 * span
            ys = np.linspace(ytop, ytop * 0.55, max(len(sub), 2))[:len(sub)]
            for yy, (_, r) in zip(ys, sub.iterrows()):
                ax.annotate(r.gene, xy=(r.logFC, r.nl), xytext=(xt, yy), fontsize=6.5, color=INK,
                            ha="left" if side == "up" else "right", va="center",
                            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.4, shrinkA=0, shrinkB=2))
        f10 = x[x["adj.P.Val"] < 0.1]
        if len(f10):
            ax.axhline(-np.log10(f10["P.Value"].max()), color=MUTED, ls="--", lw=0.7)
            ax.text(ax.get_xlim()[0], -np.log10(f10["P.Value"].max()) + 0.08, "FDR 0.1", fontsize=6, color=MUTED)
        ax.axvline(0, color=GRID, lw=0.8)
        c = cnt[(cnt.celltype == ct) & (cnt.model == "ALL")].iloc[0]
        ax.set_title(f"{ct}\n{int(c.donors_pos)} amyloid-positive vs {int(c.donors_neg)} amyloid-free donors; "
                     f"FDR<0.1: {int(c.n_FDR10)}", fontsize=8.5, loc="left")
        ax.set_xlabel("log2 fold change (Thal ≥ 1 vs Thal 0)")
    axes[0].set_ylabel("−log10 p (limma-voom, donor blocking)")
    save_figure(fig, FIG / "F28_amyloid_volcano")

    # GSEA prerank
    gs = gene_sets()
    rows = []
    for (ct, m), x in d.groupby(["celltype", "model"]):
        rnk = x[["gene", "t"]].dropna().drop_duplicates("gene").set_index("gene")["t"].sort_values(ascending=False)
        res = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=1000, min_size=10, max_size=500, seed=0,
                         outdir=None, threads=2, verbose=False).res2d
        res["celltype"], res["model"] = ct, m
        rows.append(res)
    G = pd.concat(rows)
    G = G.rename(columns={"Term": "term", "NES": "NES", "FDR q-val": "fdr"})
    G["NES"] = G["NES"].astype(float); G["fdr"] = G["fdr"].astype(float)
    G.to_csv(OUT / "limma_gsea_prerank.csv", index=False)
    print(G[G.fdr < 0.1][["celltype", "model", "term", "NES", "fdr"]].sort_values(["model", "celltype", "fdr"]).to_string(), flush=True)

    # GSEA heatmap: model ALL, terms with FDR < 0.05 in any cell type (+ program modules always shown)
    g = G[G.model == "ALL"]
    nsig = g[g.fdr < 0.01].groupby("term").size()
    terms = sorted(set(nsig[nsig >= 2].index) | {t for t in g.term if t.startswith("MODULE")})
    V = g.pivot_table(index="term", columns="celltype", values="NES").reindex(index=terms, columns=CTS)
    Q = g.pivot_table(index="term", columns="celltype", values="fdr").reindex(index=terms, columns=CTS)
    order = V.mean(axis=1).sort_values(ascending=False).index
    V, Q = V.loc[order], Q.loc[order]
    fig, ax = plt.subplots(figsize=(6.5, 0.28 * len(V) + 1.5))
    im = heatmap(ax, V.values, cmap=CMAP_DIV, vmin=-2.5, vmax=2.5)
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            if pd.notna(Q.iloc[i, j]) and Q.iloc[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=9, color=INK)
    ax.set_xticks(range(len(CTS)), CTS, rotation=30, ha="right")
    ax.set_yticks(range(len(V)), [t.replace("HALLMARK ", "").replace("MODULE ", "module: ") for t in V.index], fontsize=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("NES (red: higher in amyloid-positive)")
    ax.set_title("Ranked-list enrichment, amyloid-positive vs amyloid-free donors\n(Hallmark sets with FDR < 0.01 in ≥ 2 cell types, and program modules; * FDR < 0.05)",
                 fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F29_amyloid_gsea")
    print("done", flush=True)


if __name__ == "__main__":
    main()
