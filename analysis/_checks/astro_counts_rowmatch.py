"""Are astrocyte/EpC layers['counts'] rows a permutation of the counts rebuilt from X? (read-only diagnostic, step 38)"""
import sys, hashlib
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, counts_from_lognorm

def hashes(M):
    M = sp.csr_matrix(M); M.sort_indices()
    return [hashlib.md5(M.indices[s:e].tobytes() + np.round(M.data[s:e]).astype(np.int32).tobytes()).hexdigest()
            for s, e in zip(M.indptr[:-1], M.indptr[1:])]

def rowcorr(A, B):
    A = np.log1p(A.toarray()); B = np.log1p(B.toarray())
    A -= A.mean(1, keepdims=True); B -= B.mean(1, keepdims=True)
    return (A * B).sum(1) / np.sqrt((A * A).sum(1) * (B * B).sum(1))

a = ad.read_h5ad(GLIA_H5AD, backed="r")
for p in ["Astrocytes", "EpCs", "Oligodendrocytes"]:
    idx = np.where(a.obs["population"].astype(str).values == p)[0]
    s = a[idx].to_memory()
    R, _ = counts_from_lognorm(s.X); C = sp.csr_matrix(s.layers["counts"], dtype=np.float32)
    hr, hc = hashes(R), hashes(C)
    pos = {h: i for i, h in enumerate(hr)}
    m = np.array([pos.get(h, -1) for h in hc])
    found = m >= 0
    same_cell = found & (m == np.arange(len(m)))
    o = s.obs
    print(f"\n{p}: n={len(m)}; layer row identical to SOME rebuilt row of this population: {found.mean():.3f}; same nucleus: {same_cell.mean():.3f}")
    moved = found & ~same_cell
    if moved.any():
        for k in ["sample", "Subject", "Batch", "subpopulations"]:
            if k in o:
                print(f"  moved rows: same {k} as matched nucleus: {(o[k].astype(str).values[moved] == o[k].astype(str).values[m[moved]]).mean():.3f}")
        print("  offsets (matched index - own index), top:", pd.Series(m[moved] - np.where(moved)[0]).value_counts().head(5).to_dict())
    rng = np.random.default_rng(0); k = rng.choice(len(m), min(2000, len(m)), replace=False)
    own = rowcorr(C[k], R[k]); other = rowcorr(C[k], R[rng.permutation(k)])
    print(f"  per-nucleus log-count correlation layer vs rebuilt: own nucleus median {np.median(own):.3f}, random nucleus {np.median(other):.3f}")
    tr, tc = np.asarray(R.sum(1)).ravel(), np.asarray(C.sum(1)).ravel()
    for b in sorted(o["Batch"].astype(str).unique()):
        bb = o["Batch"].astype(str).values == b
        print(f"  Batch {b}: n={bb.sum()}, identical {same_cell[bb].mean():.3f}, found elsewhere {found[bb].mean():.3f}, "
              f"layer total/rebuilt total median {np.median(tc[bb] / np.maximum(tr[bb], 1)):.3f}, "
              f"share of nuclei with layer nnz < rebuilt nnz {(np.diff(C.indptr)[bb] < np.diff(R.indptr)[bb]).mean():.3f}")
