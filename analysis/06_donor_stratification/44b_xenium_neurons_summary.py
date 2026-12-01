"""R3 major 1: neurons in the Xenium spatial donor groups (inputs from 44a_xenium_neurons_prepare.py).

1. Composition: neuronal fraction of all grey-matter cells, interneuron fraction and D1/D2 MSN ratio, and the fraction
   of each neuronal subtype (level_3, >= 1,000 cells in total) among neurons per replicate, compared across the four
   spatial donor groups (Kruskal-Wallis) and between UPR-high or Reactive and the homeostatic replicates
   (Homeostatic 1 + 2; Mann-Whitney U; BH over the neuronal features).
2. Expression: per-replicate pseudobulks (log2 CPM over the 366 panel genes) of every neuron class (D1, D2 and D1D2
   MSNs, interneuron classes, excitatory neurons; replicates with >= 20 cells of the class); genes differing across
   the four groups (Kruskal-Wallis) and in UPR-high or Reactive vs homeostatic replicates (Mann-Whitney U), BH
   q < 0.05 within cell type; log2 fold changes of heat shock / UPR and reactive panel genes. Glial populations are
   written to the tables as a reference only, and define the neuron-enriched genes (homeostatic level >= 2-fold above
   every glial population), counted separately because the other genes can be assigned to neurons from glia.
   Spillover control: the same fold changes in neurons whose nearest non-neuronal cell lies > 30 um away (centroid
   distance; about the upper quartile), where transcripts assigned from neighbouring glia are least likely;
   oligodendroglial marker genes (OPALIN, MAL, MOG, GPR17, CSPG4) indicate how much glial signal remains.
3. Contribution of neurons to the GloScope groups: GloScope distances recomputed with all cells, without neurons and
   with neurons only, compared with the original (adata_srep.h5ad) and the reproduced all-cell distance matrices
   (Mantel, Spearman correlation of the pairwise distances, 9,999 permutations), and by how well each matrix recovers
   the original donor groups (leave-one-out 5-nearest-neighbour accuracy; null, 999 label permutations). Leiden
   clusters (5_0 graph parameters: 6 neighbours, resolution 0.9) and their adjusted Rand index with the original groups
   are written too, but are unstable with 40 samples (ARI 0.53 for the reproduction itself).
Outputs results/44_xenium_neurons/*.csv, figures/44_xenium_neurons/F48_xenium_neurons.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.metrics import adjusted_rand_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA
from style import apply_style, save_figure, heatmap, CMAP_DIV, INK, MUTED
apply_style()

OUT = RESULTS / "44_xenium_neurons"
FIG = FIGURES / "44_xenium_neurons"
FIG.mkdir(parents=True, exist_ok=True)
GROUPS = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]
GCOL = {"Homeostatic 1": "#E0A458", "Homeostatic 2": "#FFDBB5", "Reactive": "#C04ABC", "UPR-high": "#419D78"}
GABBR = {"Homeostatic 1": "H1", "Homeostatic 2": "H2", "Reactive": "R", "UPR-high": "U"}
LEIDEN = {"0": "Homeostatic 1", "1": "Reactive", "2": "Homeostatic 2", "3": "UPR-high"}
NEURON_TYPES = ["D1 MSN", "D2 MSN", "D1D2 MSN", "CHAT IN", "PTHLH IN", "TAC3 IN", "SST/NPY IN", "CCK IN", "GRIK3 IN",
                "PVALB IN", "Excitatory"]
GLIA_TYPES = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
UPR_GENES = ["HSPA1A", "HSPA1B", "HSPH1", "DNAJA1", "HSPB1", "HSPD1", "HSPE1", "HSP90AB1", "CRYAB"]
REACTIVE_GENES = ["SERPINA3", "CD44", "STAT3", "THBS1"]
SPILL_GENES = ["OPALIN", "MAL", "MOG", "GPR17", "CSPG4"]
MIN_CELLS = 20
ISOLATED_UM = 30
RNG = np.random.default_rng(0)


def groups():
    return pd.read_csv(RESULTS / "27_spatial_multipanel" / "replicates.csv", index_col=0)


def mwu(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[~np.isnan(x)], y[~np.isnan(y)]
    if len(x) < 3 or len(y) < 3:
        return np.nan
    return stats.mannwhitneyu(x, y).pvalue


def kruskal(v, g):
    xs = [v[g == k].dropna() for k in GROUPS]
    if min(len(x) for x in xs) < 2:
        return np.nan
    return stats.kruskal(*xs).pvalue


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def composition(rep):
    c3 = pd.read_csv(OUT / "counts_level3.csv", header=[0, 1, 2], index_col=0)
    g = rep.loc[c3.index, "spatial_group"]
    cond = rep.loc[c3.index, "condition"]
    neur = c3["Neuronal"]
    nl3 = neur.T.groupby(level=1).sum().T                      # level_3 neuronal subtypes
    msn = neur["MSN"]
    d1 = msn[[c for c in msn.columns if c.startswith("D1") and c != "D1D2"]].sum(1)
    d2 = msn[[c for c in msn.columns if c.startswith("D2")]].sum(1)
    f = pd.DataFrame({"Neurons (% of cells)": 100 * neur.sum(1) / c3.sum(1),
                      "Interneurons (% of neurons)": 100 * neur["Interneuron"].sum(1) / neur.sum(1),
                      "D1/D2 MSN ratio": d1 / d2})
    tot = nl3.sum().sort_values(ascending=False)
    for s in tot[tot >= 1000].index:
        f[f"{s} (% of neurons)"] = 100 * nl3[s] / neur.sum(1)
    f.insert(0, "spatial_group", g)
    f.insert(1, "condition", cond)
    f.to_csv(OUT / "composition_per_replicate.csv")
    hom = g.isin(GROUPS[:2])
    rows = []
    for c in f.columns[2:]:
        v = f[c]
        rows.append({"feature": c, "n_cells_total": int(tot.get(c.replace(" (% of neurons)", ""), 0)),
                     "median_homeostatic": v[hom].median(), "median_Reactive": v[g == "Reactive"].median(),
                     "median_UPR-high": v[g == "UPR-high"].median(), "p_kruskal": kruskal(v, g),
                     "p_Reactive_vs_hom": mwu(v[g == "Reactive"], v[hom]),
                     "p_UPR-high_vs_hom": mwu(v[g == "UPR-high"], v[hom]),
                     "p_PD_vs_control": mwu(v[cond == "PD"], v[cond == "Control"])})
    t = pd.DataFrame(rows)
    for col in ["p_kruskal", "p_Reactive_vs_hom", "p_UPR-high_vs_hom", "p_PD_vs_control"]:
        t[col.replace("p_", "q_")] = bh(t[col])
    t.to_csv(OUT / "composition_tests.csv", index=False)
    print(t.round(4).to_string(), flush=True)
    return f, t


def log_cpm(P):
    return np.log2(P.div(P.sum(1), axis=0) * 1e6 + 1)


def expression(rep):
    pb = pd.read_csv(OUT / "pseudobulk_counts.csv.gz", index_col=0)
    genes = [c for c in pb.columns if c not in ("cell_type", "n_cells")]
    res, fcs, means = [], [], []
    for ct in NEURON_TYPES + GLIA_TYPES:
        d = pb[(pb.cell_type == ct) & (pb.n_cells >= MIN_CELLS)]
        g = rep.loc[d.index, "spatial_group"]
        row = {"cell_type": ct, "n_replicates": len(d), "median_cells": d.n_cells.median(),
               **{f"n_{GABBR[k]}": int((g == k).sum()) for k in GROUPS}}
        if len(d) < 10 or min(row[f"n_{GABBR[k]}"] for k in GROUPS) < 3:   # >= 3 replicates in every group
            res.append(row)
            continue
        L = log_cpm(d[genes].astype(float))
        L = L.loc[:, (L >= np.log2(51)).mean() >= 0.5]           # >= 50 CPM in at least half of the replicates
        hom = g.isin(GROUPS[:2])
        q = bh([kruskal(L[x], g) for x in L.columns])
        row.update({"n_genes": L.shape[1], "n_q05_kruskal": int(np.nansum(q < 0.05))})
        for k in ["Reactive", "UPR-high"]:
            pk = np.array([mwu(L.loc[g == k, x], L.loc[hom, x]) for x in L.columns])
            qk = bh(pk)
            lfc = L.loc[g == k].mean() - L.loc[hom].mean()
            row[f"n_q05_{k}_vs_hom"] = int(np.nansum(qk < 0.05))
            row[f"n_up_{k}_vs_hom"] = int(np.nansum((qk < 0.05) & (lfc.values > 0)))
            fcs.append(pd.DataFrame({"cell_type": ct, "comparison": f"{k} vs homeostatic", "gene": L.columns,
                                     "log2FC": lfc.values, "p": pk, "q": qk}))
        m = L.groupby(np.where(hom, "Homeostatic", g)).mean().T
        means.append(m.assign(cell_type=ct).rename_axis("gene").reset_index())
        res.append(row)
    res = pd.DataFrame(res).set_index("cell_type")
    fcs, means = pd.concat(fcs), pd.concat(means)
    # neuron-enriched genes: homeostatic level >= 2-fold above every glial population (the rest can come from glia)
    h = means.pivot_table(index="gene", columns="cell_type", values="Homeostatic")
    glia_max = h[GLIA_TYPES].max(axis=1)
    fcs["neuron_enriched"] = [ct in NEURON_TYPES and h.loc[gn, ct] - glia_max[gn] >= 1
                              for ct, gn in zip(fcs.cell_type, fcs.gene)]
    for k in ["Reactive", "UPR-high"]:
        x = fcs[(fcs.comparison == f"{k} vs homeostatic") & (fcs.q < 0.05) & fcs.neuron_enriched]
        res[f"n_q05_{k}_vs_hom_neuron_enriched"] = x.groupby("cell_type").size().reindex(res.index)
    res.to_csv(OUT / "expression_gene_counts.csv")
    fcs.to_csv(OUT / "expression_group_log2fc.csv", index=False)
    means.to_csv(OUT / "expression_group_mean_logcpm.csv", index=False)
    print(res.to_string(), flush=True)
    return res, fcs


def isolated(rep):
    """log2FC (group vs homeostatic) in all neurons and in neurons without a non-neuronal cell within ISOLATED_UM."""
    nb = pd.read_parquet(OUT / "neurons_neighbourhood.parquet")
    X = sp.load_npz(OUT / "neurons_counts.npz").tocsr()
    genes = pd.read_csv(OUT / "genes.txt", header=None)[0].values
    out = []
    for subset, keep in [("all", np.ones(len(nb), bool)), ("isolated", nb.dist_nonneuronal.values > ISOLATED_UM)]:
        for ct in NEURON_TYPES:
            m = keep & (nb.cell_type.values == ct)
            reps = nb.replicate.values[m]
            uniq, codes = np.unique(reps, return_inverse=True)
            ind = sp.csr_matrix((np.ones(m.sum()), (codes, np.arange(m.sum()))), shape=(len(uniq), m.sum()))
            P = pd.DataFrame((ind @ X[m]).toarray(), index=uniq, columns=genes)
            n = np.bincount(codes, minlength=len(uniq))
            P = P[n >= MIN_CELLS]
            if len(P) < 10 or rep.loc[P.index, "spatial_group"].value_counts().reindex(GROUPS).fillna(0).min() < 3:
                continue
            L = log_cpm(P)
            g = rep.loc[L.index, "spatial_group"]
            hom = g.isin(GROUPS[:2])
            for k in ["Reactive", "UPR-high"]:
                for gene in UPR_GENES + REACTIVE_GENES + SPILL_GENES:
                    out.append({"subset": subset, "cell_type": ct, "comparison": f"{k} vs homeostatic", "gene": gene,
                                "log2FC": L.loc[g == k, gene].mean() - L.loc[hom, gene].mean(),
                                "p": mwu(L.loc[g == k, gene], L.loc[hom, gene]), "n_replicates": len(L),
                                "median_cells": int(np.median(n[n >= MIN_CELLS]))})
    out = pd.DataFrame(out)
    out.to_csv(OUT / "neurons_isolated_log2fc.csv", index=False)
    print(out.groupby(["subset", "cell_type"])[["n_replicates", "median_cells"]].first().to_string(), flush=True)
    return out


def knn_accuracy(d, lab, k=5):
    d = d.copy()
    np.fill_diagonal(d, np.inf)
    nn = np.argsort(d, axis=1)[:, :k]
    return np.mean([pd.Series(lab[r]).value_counts().idxmax() == lab[i] for i, r in enumerate(nn)])


def gloscope():
    s = ad.read_h5ad(DATA / "adata_srep.h5ad")
    orig = pd.DataFrame(np.asarray(s.X), index=s.obs_names, columns=s.obs_names)
    g0 = s.obs["leiden"].astype(str).map(LEIDEN)
    lab = g0.values
    iu = np.triu_indices(len(orig), 1)
    mats = {"original": orig}
    mats.update({w: pd.read_csv(OUT / f"gloscope_{w}.csv", index_col=0).loc[orig.index, orig.index]
                 for w in ["all", "no_neurons", "neurons"]})

    def mantel(a, b):
        rho = stats.spearmanr(a.values[iu], b.values[iu])[0]
        null = np.array([stats.spearmanr(a.values[iu], b.values[np.ix_(pr, pr)][iu])[0]
                         for pr in (RNG.permutation(len(orig)) for _ in range(9999))])
        return rho, (1 + np.sum(null >= rho)) / 10000
    rows = []
    for w, lab_ in [("original", "Original"), ("all", "All cells (reproduced)"), ("no_neurons", "Without neurons"),
                    ("neurons", "Neurons only")]:
        d = mats[w]
        acc = knn_accuracy(d.values, lab)
        null = np.array([knn_accuracy(d.values, RNG.permutation(lab)) for _ in range(999)])
        row = {"cell_set": lab_, "key": w, "knn_accuracy": acc, "knn_null_mean": null.mean(),
               "knn_p": (1 + np.sum(null >= acc)) / 1000}
        if w != "original":
            row["mantel_rho_vs_original"], row["mantel_p_vs_original"] = mantel(orig, d)
            row["mantel_rho_vs_all"], row["mantel_p_vs_all"] = mantel(mats["all"], d)
            x = ad.AnnData(X=d.values.astype(float))
            x.obs_names = d.index
            sc.pp.neighbors(x, n_neighbors=6, use_rep="X")
            sc.tl.leiden(x, resolution=0.9, key_added="leiden")
            pd.crosstab(g0.loc[d.index], x.obs["leiden"].values).to_csv(OUT / f"gloscope_{w}_leiden_vs_original.csv")
            row["ARI_leiden_vs_original"] = adjusted_rand_score(g0.loc[d.index], x.obs["leiden"])
        rows.append(row)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "gloscope_cell_sets.csv", index=False)
    print(t.round(3).to_string(), flush=True)
    return t


def strip(ax, f, col, t, title):
    for i, k in enumerate(GROUPS):
        v = f.loc[f.spatial_group == k, col].dropna()
        ax.boxplot([v], positions=[i], widths=0.55, showfliers=False, medianprops=dict(color=INK, lw=1),
                   boxprops=dict(color=MUTED, lw=0.6), whiskerprops=dict(color=MUTED, lw=0.6),
                   capprops=dict(color=MUTED, lw=0.6))
        ax.scatter(i + RNG.uniform(-0.15, 0.15, len(v)), v, s=12, color=GCOL[k], edgecolor=INK, lw=0.3, zorder=3)
    r = t.set_index("feature").loc[col]
    ax.set_title(f"{title}\nKruskal–Wallis p = {r.p_kruskal:.2g}", fontsize=7)
    ax.set_xticks(range(4), [GABBR[k] for k in GROUPS])
    ax.set_xlim(-0.6, 3.6)


def label(ax, s, x=-0.3, y=1.15):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")


def figure(f, t, res, fcs, iso, gl):
    fig = plt.figure(figsize=(7.2, 10))
    gs = GridSpec(4, 12, figure=fig, hspace=0.9, wspace=3, height_ratios=[1, 1.4, 1.5, 0.75])
    for i, (col, title) in enumerate([("Neurons (% of cells)", "Neurons (% of cells)"),
                                      ("Interneurons (% of neurons)", "Interneurons (% of neurons)"),
                                      ("D1/D2 MSN ratio", "D1/D2 MSN ratio")]):
        ax = fig.add_subplot(gs[0, 4 * i:4 * i + 3])
        strip(ax, f, col, t, title)
        label(ax, "ABC"[i])

    # D: neuronal subtypes, -log10 p of UPR-high / Reactive vs homeostatic
    ax = fig.add_subplot(gs[1, 0:5])
    tt = t[t.feature.str.endswith("(% of neurons)") & ~t.feature.str.startswith("Interneurons")].copy()
    tt["lab"] = tt.feature.str.replace(" (% of neurons)", "", regex=False)
    y = np.arange(len(tt))[::-1]
    for k, mk, dy in [("Reactive", "o", 0.18), ("UPR-high", "s", -0.18)]:
        p = tt[f"p_{k}_vs_hom"].values
        sig = tt[f"q_{k}_vs_hom"].values < 0.05
        ax.scatter(-np.log10(p), y + dy, color=GCOL[k], edgecolor=INK, lw=np.where(sig, 0.9, 0.3), s=16, marker=mk,
                   label=f"{k} vs homeostatic")
    ax.axvline(-np.log10(0.05), color=MUTED, lw=0.6, ls="--")
    ax.set_yticks(y, tt["lab"], fontsize=6)
    ax.set_ylim(-0.7, len(tt) - 0.3)
    ax.set_xlabel("−log10 p (Mann–Whitney U)")
    ax.set_title("Neuronal subtypes (% of neurons)", fontsize=7)
    ax.legend(fontsize=5.5, frameon=False, loc="lower right")
    label(ax, "D", x=-0.45, y=1.08)

    # E: panel genes with q < 0.05 per neuron class
    ax = fig.add_subplot(gs[1, 7:12])
    r = res.loc[[c for c in NEURON_TYPES if c in res.index and not np.isnan(res.loc[c, "n_genes"])]]
    y = np.arange(len(r))[::-1]
    for k, dy in [("Reactive", 0.2), ("UPR-high", -0.2)]:
        ax.barh(y + dy, r[f"n_q05_{k}_vs_hom"], height=0.38, color=GCOL[k], alpha=0.35, edgecolor=INK, lw=0.3)
        ax.barh(y + dy, r[f"n_q05_{k}_vs_hom_neuron_enriched"].fillna(0), height=0.38, color=GCOL[k], edgecolor=INK,
                lw=0.3, label=f"{k} vs homeostatic")
    ax.barh([np.nan], [np.nan], color="#cccccc", edgecolor=INK, lw=0.3, label="light, all genes; dark, neuron-enriched")
    ax.set_yticks(y, [f"{c} ({int(n)})" for c, n in zip(r.index, r.n_replicates)], fontsize=6)
    ax.set_xlabel("Panel genes with q < 0.05")
    ax.set_title("Differential expression (pseudobulk)", fontsize=7)
    ax.legend(fontsize=5.5, frameon=False, loc="lower right")
    label(ax, "E", x=-0.5, y=1.08)

    # F: log2FC of program genes in each neuron class
    ax = fig.add_subplot(gs[2, 0:8])
    gen = [x for x in UPR_GENES if x != "HSPB1"] + REACTIVE_GENES      # HSPB1 below the expression filter in neurons
    cts = list(r.index)
    cols = [(ct, k) for k in ["UPR-high", "Reactive"] for ct in cts]
    ff = fcs.set_index(["cell_type", "comparison", "gene"])
    M = np.full((len(gen), len(cols)), np.nan)
    Q = np.full_like(M, np.nan)
    for j, (ct, k) in enumerate(cols):
        for i, gname in enumerate(gen):
            key = (ct, f"{k} vs homeostatic", gname)
            if key in ff.index:
                M[i, j], Q[i, j] = ff.loc[key, "log2FC"], ff.loc[key, "q"]
    v = 2.5
    im = heatmap(ax, M, cmap=CMAP_DIV, vmin=-v, vmax=v)
    for i, j in zip(*np.where(Q < 0.05)):
        ax.text(j, i, "*", ha="center", va="center", fontsize=6, color=INK)
    ax.set_yticks(range(len(gen)), gen, fontsize=5.5, style="italic")
    ax.set_xticks(range(len(cols)), [c for c, _ in cols], rotation=90, fontsize=5.5)
    ax.axvline(len(cts) - 0.5, color=INK, lw=0.8)
    ax.axhline(len(gen) - len(REACTIVE_GENES) - 0.5, color=INK, lw=0.5)
    for x0, k in [((len(cts) - 1) / 2, "UPR-high"), (len(cts) + (len(cts) - 1) / 2, "Reactive")]:
        ax.text(x0, -1.0, f"{k} vs homeostatic", ha="center", fontsize=6.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015, extend="both")
    cb.set_label("log2 fold change", fontsize=6)
    cb.ax.tick_params(labelsize=6)
    label(ax, "F", x=-0.1, y=1.1)

    # G: spillover control, all vs isolated neurons (UPR-high vs homeostatic)
    ax = fig.add_subplot(gs[2, 9:12])
    w = iso[iso.comparison == "UPR-high vs homeostatic"].pivot_table(index=["cell_type", "gene"], columns="subset",
                                                                      values="log2FC").dropna().reset_index()
    for gene_set, col, lab in [(UPR_GENES, "#419D78", "heat shock / UPR"), (REACTIVE_GENES, "#C04ABC", "reactive"),
                               (SPILL_GENES, "#7f7f7f", "oligodendroglial")]:
        s = w[w.gene.isin(gene_set)]
        ax.scatter(s["all"], s["isolated"], s=10, color=col, edgecolor=INK, lw=0.2, label=lab)
    lim = [min(w["all"].min(), w["isolated"].min()) - 0.2, max(w["all"].max(), w["isolated"].max()) + 0.2]
    ax.plot(lim, lim, color=MUTED, lw=0.6, ls="--")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("log2FC, all neurons")
    ax.set_ylabel(f"log2FC, neurons > {ISOLATED_UM} µm from\nnon-neuronal cells")
    ax.set_title("UPR-high vs homeostatic", fontsize=7)
    ax.legend(fontsize=5, frameon=False, loc="upper left", handletextpad=0.1)
    label(ax, "G", x=-0.55, y=1.1)

    # H: GloScope with and without neurons
    g2 = gl[gl.key != "original"]
    ax = fig.add_subplot(gs[3, 2:6])
    y = np.arange(len(g2))[::-1]
    ax.barh(y, g2.mantel_rho_vs_all, color="#9e9e9e", edgecolor=INK, lw=0.3)
    ax.set_yticks(y, g2.cell_set, fontsize=6)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Correlation with all-cell\nGloScope distances (ρ)")
    label(ax, "H", x=-0.85, y=1.2)
    ax = fig.add_subplot(gs[3, 8:12])
    y = np.arange(len(gl))[::-1]
    ax.barh(y, gl.knn_accuracy, color="#9e9e9e", edgecolor=INK, lw=0.3)
    ax.scatter(gl.knn_null_mean, y, marker="|", s=60, color=INK, zorder=3, label="permuted labels")
    ax.set_yticks(y, gl.cell_set, fontsize=6)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Donor groups recovered\n(5-NN accuracy)")
    ax.legend(fontsize=5.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), handletextpad=0.2)
    save_figure(fig, FIG / "F48_xenium_neurons")


def main():
    rep = groups()
    f, t = composition(rep)
    res, fcs = expression(rep)
    iso = isolated(rep)
    gl = gloscope()
    figure(f, t, res, fcs, iso, gl)


if __name__ == "__main__":
    main()
