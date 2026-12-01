"""Inputs for manuscript Fig. 1B (glial UMAP + frequencies) and Fig. 1C (population marker dot plot), redrawn for clarity.

No UMAP of the glia object is stored (complete_glia_*.h5ad hold only obsm['X_pca'], 20 components), so the embedding is
recomputed here from that X_pca (kNN k = 30, UMAP min_dist 0.4, seed 0); the layout therefore differs from the
published panel, the populations and their colours do not.
Per population, the mean log-normalised expression and the fraction of nuclei with any expression are computed for
every gene from X (log1p of normalised counts; layers['counts'] is not used).
Outputs results/49_fig1bc/: umap.parquet (UMAP1, UMAP2, population, Condition, Region, unit) and
population_gene_stats.parquet (population x gene mean and fraction).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, GLIA_H5AD

OUT = RESULTS / "49_fig1bc"; OUT.mkdir(parents=True, exist_ok=True)
CHUNK = 20000


def strs(d):
    return d.asstr()[:] if h5py.check_string_dtype(d.dtype) else d[:].astype(str)


def read_index(g):
    return strs(g[g.attrs["_index"]])


def read_col(g):
    if isinstance(g, h5py.Group):
        return np.asarray(pd.Categorical.from_codes(g["codes"][:], strs(g["categories"])).astype(str))
    return strs(g)


def main():
    with h5py.File(GLIA_H5AD, "r") as h:   # obs of the h5ad itself (the CSV is in another row order)
        names = read_index(h["obs"])
        genes = read_index(h["var"])
        pca = h["obsm"]["X_pca"][:]
        obs = pd.DataFrame({k: read_col(h["obs"][k]) for k in
                            ["population", "subpopulations", "Condition", "Region", "Subject"]}, index=names)
        obs["unit"] = obs["Subject"] + "_" + obs["Region"]
        pops = obs["population"].astype(str).values
        cats = sorted(set(pops))
        ind = sp.csr_matrix((np.ones(len(pops)), (np.searchsorted(cats, pops), np.arange(len(pops)))),
                            shape=(len(cats), len(pops)))
        X = h["X"]
        indptr = X["indptr"][:]
        S = np.zeros((len(cats), len(genes))); N = np.zeros_like(S)
        for a in range(0, len(names), CHUNK):
            b = min(a + CHUNK, len(names))
            lo, hi = indptr[a], indptr[b]
            M = sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, len(genes)))
            S += ind[:, a:b] @ M
            N += ind[:, a:b] @ (M > 0).astype(np.float32)
            print(f"expression {b}/{len(names)}", flush=True)
    n = np.asarray(ind.sum(1)).ravel()[:, None]
    stats = pd.concat({"mean": pd.DataFrame(S / n, index=cats, columns=genes),
                       "frac": pd.DataFrame(N / n, index=cats, columns=genes)}, names=["stat", "population"])
    stats.to_parquet(OUT / "population_gene_stats.parquet")

    import anndata as ad
    import scanpy as sc
    a = ad.AnnData(obs=pd.DataFrame(index=names)); a.obsm["X_pca"] = pca
    sc.pp.neighbors(a, n_neighbors=30, use_rep="X_pca", random_state=0)
    sc.tl.umap(a, min_dist=0.4, random_state=0)
    u = obs[["population", "subpopulations", "Condition", "Region", "unit"]].copy()
    u[["UMAP1", "UMAP2"]] = a.obsm["X_umap"]
    u.to_parquet(OUT / "umap.parquet")
    print("done", u.shape, dict(zip(cats, n.ravel().astype(int))))


if __name__ == "__main__":
    main()
