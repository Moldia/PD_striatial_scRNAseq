"""MOFAcell: multicellular factor analysis of the snRNA-seq pseudobulks (Reviewer 1, comment 15; Sergio 2026-10-21).

Follows the MOFAcell workflow (Ramirez Flores et al. 2023, eLife; liana-py implementation): one view per cell
population (36a pseudobulks), samples = donor x region units, MOFA2 fitted on the union of units so that a unit
missing a population is missing only that view.
Per view: edgeR-style expression filter (decoupler filter_by_expr: min_count 10, min_total_count 15), sex-chromosome
genes removed (UPR-high donors are all male; same list as 30a), log1p CPM/1e4, top N_HVG variable genes. Genes that
are markers of another population (>= 4-fold above every other population, top 50 per population) are removed from
the variable genes of all views but their own (liana filter_view_markers), so that ambient RNA does not create
artificial sharing between views.
Outputs (results/36_mofacell/): mofacell.h5mu (log-CPM of all filtered genes per view + factors), mofa_model.hdf5,
factor_scores.csv, loadings.csv.gz (view, gene, factor, weight), variance_explained.csv (view x factor R2), markers.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import muon as mu
import decoupler as dc
import liana as li
import h5py
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

OUT = RESULTS / "36_mofacell"
VIEWS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs", "Vascular", "PM", "Fibroblasts"]
N_HVG, N_FACTORS, N_MARKERS, SEED = 3000, 10, 50, 1337
TAG = ""
if len(sys.argv) > 1:   # robustness refits: 36b_mofacell_run.py <n_hvg> <n_factors> <seed> -> results/36_mofacell/refit_<tag>/
    N_HVG, N_FACTORS, SEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    TAG = f"refit_hvg{N_HVG}_k{N_FACTORS}_s{SEED}"
SEX_GENES = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "TXLNGY", "NLGN4Y",
             "PCDH11Y", "TBL1Y", "LINC00278", "PRKY", "SRY", "AMELY", "TTTY14", "TTTY15", "TTTY10", "LINC00280",
             "ZFY-AS1", "RPS4XP", "XIST-AS1", "KDM6A"}


def markers(views):
    """population markers from the pseudobulks: mean CPM >= 4-fold the highest other population."""
    cpm = {}
    for v, a in views.items():
        x = np.asarray(a.X.sum(axis=0)).ravel() if hasattr(a.X, "toarray") else a.X.sum(axis=0)
        lib = np.asarray(a.X.sum(axis=1)).ravel()
        m = (a.X.toarray() if hasattr(a.X, "toarray") else a.X) / lib[:, None] * 1e6
        cpm[v] = pd.Series(m.mean(axis=0), index=a.var_names)
    C = pd.DataFrame(cpm).fillna(0)
    rows = []
    for v in C:
        other = C.drop(columns=v).max(axis=1)
        lfc = np.log2((C[v] + 1) / (other + 1))
        top = lfc[(lfc > 2) & (C[v] > 20)].sort_values(ascending=False).head(N_MARKERS)
        rows += [dict(view=v, gene=g, log2fc=x, cpm=C.loc[g, v]) for g, x in top.items()]
    return pd.DataFrame(rows)


def main():
    out = OUT / TAG if TAG else OUT
    out.mkdir(exist_ok=True)
    views = {v: ad.read_h5ad(OUT / f"pseudobulk_{v}.h5ad") for v in VIEWS}
    mk = markers(views)
    mk.to_csv(OUT / "markers.csv", index=False)
    mods = {}
    for v, a in views.items():
        a = a[:, ~a.var_names.isin(SEX_GENES)].copy()
        dc.pp.filter_by_expr(a, min_count=10, min_total_count=15)
        a.layers["counts"] = a.X.copy()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="seurat")
        a.var_names = v + ":" + a.var_names   # MuData / filter_view_markers expect view:gene
        mods[v] = a
        print(v, a.shape, "hvg", int(a.var.highly_variable.sum()), flush=True)
    md = mu.MuData(mods)
    md.update()
    li.multi.filter_view_markers(md, markers=mk.groupby("view").gene.apply(list).to_dict(), var_column="highly_variable",
                                 inplace=True)
    md.update()
    hv = pd.concat([md.mod[v].var.highly_variable for v in VIEWS])
    md.var["highly_variable"] = hv.reindex(md.var_names).fillna(False).astype(bool).values
    for v in VIEWS:
        print(v, "hvg after marker filter", int(md.mod[v].var.highly_variable.sum()))
    obs = pd.concat([md.mod[v].obs[["Subject", "Region", "Condition"]] for v in VIEWS])
    obs = obs[~obs.index.duplicated()].reindex(md.obs_names)
    for c in obs:
        md.obs[c] = obs[c].values
    mu.tl.mofa(md, use_obs="union", n_factors=N_FACTORS, convergence_mode="medium", seed=SEED,
               outfile=str(out / "mofa_model.hdf5"), use_var="highly_variable", quiet=True)
    F = pd.DataFrame(md.obsm["X_mofa"], index=md.obs_names, columns=[f"Factor{i + 1}" for i in range(N_FACTORS)])
    F.join(obs).to_csv(out / "factor_scores.csv")
    L = pd.DataFrame(md.varm["LFs"], index=md.var_names, columns=F.columns)
    L = L.dropna(how="all").stack().rename("weight").reset_index()
    L[["view", "gene"]] = L.level_0.str.split(":", n=1, expand=True)
    L.rename(columns={"level_1": "factor"})[["view", "gene", "factor", "weight"]].to_csv(out / "loadings.csv.gz",
                                                                                         index=False)
    with h5py.File(out / "mofa_model.hdf5", "r") as f:
        g = f["variance_explained"]["r2_per_factor"]
        r2 = g[list(g.keys())[0]][()]
        vnames = [x.decode() if isinstance(x, bytes) else x for x in f["views"]["views"][()]]
    R2 = pd.DataFrame(r2, index=vnames, columns=F.columns)
    R2.to_csv(out / "variance_explained.csv")
    print(R2.round(1).to_string())
    md.write(out / "mofacell.h5mu")


if __name__ == "__main__":
    main()
