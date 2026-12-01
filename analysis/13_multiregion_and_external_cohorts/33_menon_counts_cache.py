"""Cache the Menon 2026 astrocyte and microglia raw counts (putamen, substantia nigra, cingulate, middle temporal gyrus) as two h5ad files, so that the
module-consistency pipeline (scripts 16, 16b, 16c, 17) can run on Menon exactly as on the other datasets.
Output: <DATA>/external_validation/menon2026/menon_{astro,micro}_counts.h5ad  (obs: donor, region, condition)
"""
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA
try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem
H5 = DATA / "external_validation" / "menon2026" / "menon2026_complete_rna.h5ad"
obs = pd.read_parquet(RESULTS / "30_menon2026" / "obs.parquet")
for tag, lab in [("astro", "Astrocyte"), ("micro", "Microglia")]:
    sel = (obs.author_cell_type.astype(str) == lab) & obs.region.astype(str).isin(["PUT", "SN", "CING", "MTG"])
    rows = np.where(sel.values)[0]
    with h5py.File(H5, "r") as f:
        g = f["raw"]["X"]; n_genes = int(g.attrs["shape"][1]); indptr = g["indptr"][:]
        sym = read_elem(f["raw"]["var"])["feature_name"].astype(str).values
        D, I, L = [], [], []
        for b0 in range(0, len(indptr) - 1, 200_000):
            b1 = min(b0 + 200_000, len(indptr) - 1); blk = rows[(rows >= b0) & (rows < b1)]
            if len(blk):
                s, e = indptr[b0], indptr[b1]; d = g["data"][s:e]; ix = g["indices"][s:e]
                for r in blk:
                    a, b = indptr[r] - s, indptr[r + 1] - s; D.append(d[a:b]); I.append(ix[a:b]); L.append(b - a)
    M = sp.csr_matrix((np.concatenate(D).astype(np.float32), np.concatenate(I), np.concatenate([[0], np.cumsum(L)])), shape=(len(rows), n_genes))
    a = ad.AnnData(M, obs=pd.DataFrame(index=obs.index.values[rows]))
    a.var_names = sym; a.var_names_make_unique()
    o = obs.iloc[rows]
    a.obs["donor"] = o.donor_id.astype(str).values; a.obs["region"] = o.region.astype(str).values
    a.obs["condition"] = np.where(o.disease.astype(str).values == "normal", "Control", "PD")
    a.write_h5ad(H5.parent / f"menon_{tag}_counts.h5ad", compression="gzip")
    print(tag, a.shape, flush=True)
