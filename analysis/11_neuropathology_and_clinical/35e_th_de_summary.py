"""Summary of the TH-depletion transcriptional analysis (35d) and Hallmark GSEA (Reviewer 1, comment 10).

1. Genes associated with TH depletion per cell type and model: number at p < 0.001 against the number expected by
   chance (0.001 x genes tested) and at FDR < 0.1.
2. camera tests of the four program modules (inter-gene correlation estimated).
3. Ranked-list enrichment (gseapy prerank on the moderated t, 1,000 permutations, seed 0) of MSigDB Hallmark 2020 for
   the two main models (all samples adjusted for condition; PD samples), as in 24d.
Outputs results/35_th/th_depletion_{gene_counts,camera,gsea_prerank,top_genes}.csv,
figures/35_th/F38_th_depletion_de.{pdf,png} (Response Figure 11N-P).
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
from common import RESULTS, FIGURES
from style import apply_style, save_figure, CMAP_DIV, heatmap

IN = RESULTS / "35_th" / "de"
OUT = RESULTS / "35_th"
FIG = FIGURES / "35_th"
HALLMARK = Path.home() / ".cache" / "gseapy" / "Enrichr.MSigDB_Hallmark_2020.gmt"
CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
MODELS = {"all_unadj": "All samples", "all_adj": "All, adj. condition", "pd_only": "PD samples"}
MAIN = ["all_adj", "pd_only"]
SETS = {"astro_UPR_m1": "Astro UPR", "astro_Reactive_m22": "Astro Reactive", "micro_UPR_m9": "Micro UPR",
        "micro_Reactive_m5": "Micro Reactive"}


def hallmark():
    gs = {}
    for line in open(HALLMARK):
        f = line.rstrip("\n").split("\t")
        gs[f[0]] = [g for g in f[2:] if g]
    return gs


def main():
    D = pd.concat([pd.read_csv(IN / f"{ct}__th_depletion_limma.csv.gz") for ct in CTS])
    C = pd.concat([pd.read_csv(IN / f"{ct}__th_depletion_camera.csv") for ct in CTS])
    cnt = (D.groupby(["celltype", "model", "without_A7C"])
             .agg(genes_tested=("gene", "size"), n_p001=("P.Value", lambda p: int((p < 0.001).sum())),
                  n_fdr10=("adj.P.Val", lambda q: int((q < 0.1).sum())), n_samples=("n_samples", "first"),
                  n_donors=("n_donors", "first")).reset_index())
    cnt["expected_p001"] = cnt.genes_tested * 0.001
    cnt.to_csv(OUT / "th_depletion_gene_counts.csv", index=False)
    C.to_csv(OUT / "th_depletion_camera.csv", index=False)
    top = D[D["adj.P.Val"] < 0.1]
    top[["celltype", "model", "without_A7C", "gene", "logFC", "t", "P.Value", "adj.P.Val"]].to_csv(
        OUT / "th_depletion_top_genes.csv", index=False)

    gs = hallmark()
    rows = []
    for ct in CTS:
        for m in MAIN:
            for sens in [False, True]:
                d = D[(D.celltype == ct) & (D.model == m) & (D.without_A7C == sens)]
                rnk = d[["gene", "t"]].dropna().drop_duplicates("gene").set_index("gene")["t"].sort_values(ascending=False)
                r = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=1000, min_size=10, max_size=500, seed=0,
                               outdir=None, threads=2, verbose=False).res2d
                r["celltype"], r["model"], r["without_A7C"] = ct, m, sens
                rows.append(r)
    G = pd.concat(rows).rename(columns={"Term": "term", "FDR q-val": "fdr", "Lead_genes": "leading_edge"})
    G["NES"], G["fdr"] = G.NES.astype(float), G.fdr.astype(float)
    G[["celltype", "model", "without_A7C", "term", "NES", "fdr", "leading_edge"]].to_csv(
        OUT / "th_depletion_gsea_prerank.csv", index=False)

    pd.set_option("display.width", 250)
    print(cnt.to_string())
    print(C[C.PValue < 0.05].to_string())
    sig = G[G.fdr < 0.05]
    print(sig.pivot_table(index="term", columns=["celltype", "model", "without_A7C"], values="NES").round(2).to_string())
    figure(cnt, C, G)


def figure(cnt, C, G):
    apply_style()
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.4), gridspec_kw=dict(width_ratios=[1.3, 0.9, 1.4], wspace=0.75))
    # a: observed vs expected genes at p < 0.001
    ax = axes[0]
    c = cnt[~cnt.without_A7C]
    w = 0.26
    for j, (m, lab) in enumerate(MODELS.items()):
        x = c[c.model == m].set_index("celltype").reindex(CTS)
        ax.bar(np.arange(4) + (j - 1) * w, x.n_p001, w, color=plt.cm.Greys(0.35 + 0.25 * j), edgecolor="k", lw=0.4,
               label=lab)
        ax.scatter(np.arange(4) + (j - 1) * w, x.expected_p001, marker="_", s=120, color="crimson", zorder=3,
                   label="expected by chance" if j == 0 else None)
    ax.set_xticks(range(4), ["Astro", "Micro", "Oligo", "OPC"])
    ax.set_ylabel("Genes with p < 0.001")
    ax.set_title("a  Genes associated with TH depletion", loc="left")
    ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    # b: camera modules (signed -log10 p), main models
    ax = axes[1]
    cc = C[~C.without_A7C].copy()
    cc["s"] = np.where(cc.Direction == "Up", 1, -1) * -np.log10(cc.PValue)
    cols = [(ct, m) for ct in CTS for m in MAIN]
    M = np.array([[cc[(cc.set == s) & (cc.celltype == ct) & (cc.model == m)].s.iloc[0] for ct, m in cols] for s in SETS])
    im = heatmap(ax, M, cmap=CMAP_DIV, vmin=-3, vmax=3)
    ax.set_yticks(range(len(SETS)), list(SETS.values()), fontsize=7)
    ax.set_xticks(range(len(cols)), [f"{ct[:5]} {'all' if m == 'all_adj' else 'PD'}" for ct, m in cols],
                  rotation=60, ha="right", fontsize=6.5)
    ax.set_title("b  Program modules (camera)", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03)
    cb.set_label("signed −log10 p", fontsize=6.5)
    # c: Hallmark NES for terms with FDR < 0.05 in a main model (with A7C) and the same sign without A7C
    ax = axes[2]
    g = G[~G.without_A7C]
    gs_ = G[G.without_A7C].set_index(["celltype", "model", "term"])
    keep = []
    for _, r in g[g.fdr < 0.05].iterrows():
        k = (r.celltype, r.model, r.term)
        if k in gs_.index and np.sign(gs_.loc[k, "NES"]) == np.sign(r.NES) and gs_.loc[k, "fdr"] < 0.25:
            keep.append(r.term)
    terms = sorted(set(keep), key=lambda t: -g[g.term == t].NES.abs().max())[:18]
    N = np.array([[g[(g.term == t) & (g.celltype == ct) & (g.model == m)].NES.iloc[0]
                   if len(g[(g.term == t) & (g.celltype == ct) & (g.model == m)]) else np.nan for ct, m in cols]
                  for t in terms]) if terms else np.zeros((1, len(cols)))
    Q = np.array([[g[(g.term == t) & (g.celltype == ct) & (g.model == m)].fdr.iloc[0]
                   if len(g[(g.term == t) & (g.celltype == ct) & (g.model == m)]) else np.nan for ct, m in cols]
                  for t in terms]) if terms else np.ones((1, len(cols)))
    im = heatmap(ax, N, cmap=CMAP_DIV, vmin=-2.5, vmax=2.5)
    for i in range(N.shape[0]):
        for j in range(N.shape[1]):
            if Q[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=8)
    ax.set_yticks(range(len(terms)), terms if terms else ["none"], fontsize=6.5)
    ax.set_xticks(range(len(cols)), [f"{ct[:5]} {'all' if m == 'all_adj' else 'PD'}" for ct, m in cols],
                  rotation=60, ha="right", fontsize=6.5)
    ax.set_title("c   Hallmark pathways vs TH depletion", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label("NES (+, higher with TH loss)", fontsize=6.5)
    fig.text(0.99, -0.12, "* FDR < 0.05; shown: FDR < 0.05 in one model, same sign and FDR < 0.25 without A7 caudate",
             ha="right", fontsize=6.5)
    save_figure(fig, FIG / "F38_th_depletion_de")


if __name__ == "__main__":
    main()
