"""R3 major 1: neurons in the Xenium (GloScope) spatial donor groups.

Two modes (python 44a_xenium_neurons_prepare.py <mode>):
  tables          per-replicate cell counts (level_2 and level_3) and raw-count pseudobulks of neuronal and glial cell
                  types, computed on the cells used for GloScope (striatal grey matter, group != ND, >= 2 counts,
                  replicates with >= 500 cells; as in 5_0_sample_rep_patpy.ipynb cells 9-20)
  gloscope_<set>  GloScope distance matrix (patpy GloScope_py, X_pca, k = 6, as in 5_0) recomputed on a subset of the
                  same cells: all (reproduction), no_neurons (cell class != Neuronal) or neurons (Neuronal only).
                  X_pca is the PCA of all cells, so the subsets share one embedding.
  neighbours      per-neuron table (replicate, cell type, distance to the nearest non-neuronal cell, number of
                  non-neuronal cells within 20 um) and raw counts of every neuron, to test whether neuronal expression
                  differences persist in neurons without non-neuronal neighbours (segmentation spillover control)
Outputs in results/44_xenium_neurons/.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

OUT = RESULTS / "44_xenium_neurons"
OUT.mkdir(parents=True, exist_ok=True)
H5AD = DATA / "adata_annotated_for_sample_representation.h5ad"   # written by 5_0 cell 11 (grey matter, group != ND)
MIN_CELLS = 500
GLIA = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]          # microglia are in cell class 'Immune'
SETS = {"all": None, "no_neurons": lambda o: o["cell class"].astype(str) != "Neuronal",
        "neurons": lambda o: o["cell class"].astype(str) == "Neuronal"}


IN_CLASS = {"CHAT": "CHAT IN", "PTHLH": "PTHLH IN", "PTHLH/MOXD1": "PTHLH IN", "TAC3": "TAC3 IN",
            "SST/NPY": "SST/NPY IN", "SST/NPY/DACH1": "SST/NPY IN", "SST/GRIK3": "SST/NPY IN",
            "CCK": "CCK IN", "CCK/CHST9": "CCK IN", "CCK/VIP": "CCK IN", "CCK/VIP/CXCL14": "CCK IN",
            "GRIK3": "GRIK3 IN", "GRIK3/DACH1": "GRIK3 IN", "PVALB/GRIK3": "PVALB IN", "PVALB/TMEM132C": "PVALB IN"}


def cell_type(o):
    """Pseudobulk cell types: MSN classes, interneuron classes (level_3 grouped by IN_CLASS), excitatory neurons and
    the glial populations."""
    l2, l3 = o["level_2"].astype(str), o["level_3"].astype(str)
    t = pd.Series("", index=o.index)
    t[(l2 == "MSN") & l3.str.startswith("D1") & (l3 != "D1D2")] = "D1 MSN"
    t[(l2 == "MSN") & l3.str.startswith("D2")] = "D2 MSN"
    t[(l2 == "MSN") & (l3 == "D1D2")] = "D1D2 MSN"
    m = (l2 == "Interneuron").values
    t[m] = l3[m].map(IN_CLASS).fillna("").values
    t[l2 == "Excitatory"] = "Excitatory"
    for p in GLIA:
        t[l2 == p] = p
    return t


def load():
    a = ad.read_h5ad(H5AD)
    a.X = a.layers["raw"]
    tot = np.asarray(a.X.sum(axis=1)).ravel()
    a = a[tot >= 2].copy()                                   # sc.pp.filter_cells(min_counts=2)
    n = a.obs["replicate"].value_counts()
    a = a[a.obs["replicate"].isin(n.index[n >= MIN_CELLS])].copy()   # patpy filter_small_samples(500)
    return a


def tables(a):
    o = a.obs
    pd.crosstab(o["replicate"], o["level_2"].astype(str)).to_csv(OUT / "counts_level2.csv")
    pd.crosstab(o["replicate"], [o["cell class"].astype(str), o["level_2"].astype(str), o["level_3"].astype(str)]) \
        .to_csv(OUT / "counts_level3.csv")
    t = cell_type(o)
    X = sp.csr_matrix(a.X)
    rows = []
    for ct in sorted(t[t != ""].unique()):
        m = (t == ct).values
        reps = o["replicate"].astype(str).values[m]
        uniq = np.unique(reps)
        ind = sp.csr_matrix((np.ones(m.sum()), (pd.Categorical(reps, uniq).codes, np.arange(m.sum()))),
                            shape=(len(uniq), m.sum()))
        pb = pd.DataFrame((ind @ X[m]).toarray(), index=uniq, columns=a.var_names)
        pb.insert(0, "n_cells", pd.Series(reps).value_counts().reindex(uniq).values)
        pb.insert(0, "cell_type", ct)
        rows.append(pb)
    pd.concat(rows).rename_axis("replicate").to_csv(OUT / "pseudobulk_counts.csv.gz")
    print(pd.crosstab(o["replicate"], t).describe().T, flush=True)


def neighbours(a):
    from scipy.spatial import cKDTree
    o = a.obs
    t = cell_type(o)
    xy = np.asarray(a.obsm["spatial"], dtype=float)
    neur = (o["cell class"].astype(str) == "Neuronal").values
    rows = []
    for r in o["replicate"].astype(str).unique():
        m = (o["replicate"].astype(str) == r).values
        tree = cKDTree(xy[m & ~neur])
        q = np.where(m & neur)[0]
        d, _ = tree.query(xy[q], k=1)
        n20 = np.array([len(x) for x in tree.query_ball_point(xy[q], r=20)])
        rows.append(pd.DataFrame({"replicate": r, "cell_type": t.values[q], "dist_nonneuronal": d,
                                  "n_nonneuronal_20um": n20, "row": q}))
    d = pd.concat(rows)
    d = d[d.cell_type != ""]
    X = sp.csr_matrix(a.X)[d["row"].values]
    d.index = a.obs_names[d["row"].values]
    d.drop(columns="row").to_parquet(OUT / "neurons_neighbourhood.parquet")
    sp.save_npz(OUT / "neurons_counts.npz", X)
    pd.Series(a.var_names).to_csv(OUT / "genes.txt", index=False, header=False)
    print(d.groupby("cell_type")[["dist_nonneuronal", "n_nonneuronal_20um"]].describe().T, flush=True)


def gloscope(a, which):
    import patpy
    keep = SETS[which]
    if keep is not None:
        a = a[keep(a.obs).values].copy()
    g = patpy.tl.GloScope_py(sample_key="replicate", layer="X_pca", k=6, use_gpu=False)
    g.prepare_anndata(a)
    d = pd.DataFrame(np.asarray(g.calculate_distance_matrix(force=True)), index=g.samples, columns=g.samples)
    d.to_csv(OUT / f"gloscope_{which}.csv")
    print(which, a.n_obs, "cells", d.shape, flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    a = load()
    print(a.n_obs, "cells", a.obs["replicate"].nunique(), "replicates", flush=True)
    if mode == "tables":
        tables(a)
    elif mode == "neighbours":
        neighbours(a)
    else:
        gloscope(a, mode.replace("gloscope_", ""))
