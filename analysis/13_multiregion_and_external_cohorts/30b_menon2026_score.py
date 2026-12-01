"""Menon et al. 2026 (Corces lab; Banner Sun Health cohort; 80 PD / 21 control; putamen, substantia nigra, cingulate, MTG,
cerebellum; 10x multiome, RNA). Score the same UPR / Reactive modules in astrocytes and microglia (author labels).

Reads raw counts (raw/X) of the CELLxGENE h5ad in row blocks, keeps Astrocyte / Microglia nuclei of PUT, SN, CING, MTG,
normalises (1e4, log1p) and scores exactly as script 06a (sc.tl.score_genes, random_state=0, per cell type across regions).
Output: results/30_menon2026/cell_scores.parquet  (donor, region, condition, given_celltype, score_*, n_counts)
"""
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, MODULES, MODULES_SC, DATA

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

OUT = RESULTS / "30_menon2026"
H5 = DATA / "external_validation" / "menon2026" / "menon2026_complete_rna.h5ad"
REGIONS = ["PUT", "SN", "CING", "MTG"]
CT = {"Astrocyte": "Astrocytes", "Microglia": "Microglia"}

obs = pd.read_parquet(OUT / "obs.parquet")
sel = obs.author_cell_type.astype(str).isin(CT) & obs.region.astype(str).isin(REGIONS)
rows = np.where(sel.values)[0]
print("selected nuclei:", len(rows), obs[sel].groupby(["region", "author_cell_type"], observed=True).size().to_dict(), flush=True)

with h5py.File(H5, "r") as f:
    g = f["raw"]["X"]
    print("raw/X attrs:", dict(g.attrs), flush=True)
    n_genes = int(g.attrs["shape"][1])
    indptr = g["indptr"][:]
    var = read_elem(f["raw"]["var"])
    sym = var["feature_name"].astype(str).values if "feature_name" in var else var.index.astype(str).values
    chunks_d, chunks_i, lens = [], [], []
    BLK = 200_000
    pos = 0
    for b0 in range(0, len(indptr) - 1, BLK):
        b1 = min(b0 + BLK, len(indptr) - 1)
        in_blk = rows[(rows >= b0) & (rows < b1)]
        if len(in_blk):
            s, e = indptr[b0], indptr[b1]
            d = g["data"][s:e]; ix = g["indices"][s:e]
            for r in in_blk:
                a, b = indptr[r] - s, indptr[r + 1] - s
                chunks_d.append(d[a:b]); chunks_i.append(ix[a:b]); lens.append(b - a)
        print(f"block {b0}-{b1}: kept {len(lens)} cells", flush=True)

ptr = np.concatenate([[0], np.cumsum(lens)])
M = sp.csr_matrix((np.concatenate(chunks_d).astype(np.float32), np.concatenate(chunks_i), ptr), shape=(len(rows), n_genes))
del chunks_d, chunks_i
a = ad.AnnData(M, obs=pd.DataFrame(index=obs.index.values[rows]))
a.var_names = sym; a.var_names_make_unique()
o = obs.iloc[rows]
a.obs["donor"] = o.donor_id.astype(str).values
a.obs["region"] = o.region.astype(str).values
a.obs["given_celltype"] = o.author_cell_type.astype(str).map(CT).values
a.obs["condition"] = np.where(o.disease.astype(str).values == "normal", "Control", "PD")
a.obs["n_counts"] = np.asarray(M.sum(1)).ravel()
print(a, "integer-valued:", bool(np.allclose(M.data[:1000], np.round(M.data[:1000]))), "max", M.data.max(), flush=True)

sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
out, genes = [], []
for ct, mods in MODULES.items():
    sub = a[a.obs.given_celltype == ct].copy()
    sub_dir = "astrocytes" if ct == "Astrocytes" else "microglia"
    todo = {"upr": mods["upr"], "reactive": mods["reactive"]}
    if ct == "Astrocytes":
        todo["reactive_m22"] = 22
    for name, num in todo.items():
        gl = pd.read_csv(MODULES_SC / sub_dir / f"module{num}.csv")["Gene"].tolist()
        present = [x for x in gl if x in sub.var_names]
        sc.tl.score_genes(sub, present, score_name=f"score_{name}", random_state=0)
        genes.append((ct, name, len(gl), len(present)))
    out.append(sub.obs[["donor", "region", "condition", "given_celltype", "n_counts"] + [c for c in sub.obs if c.startswith("score_")]])
cells = pd.concat(out); cells["dataset"] = "menon2026"
cells.to_parquet(OUT / "cell_scores.parquet")
pd.DataFrame(genes, columns=["celltype", "score", "n_genes", "n_present"]).to_csv(OUT / "module_gene_overlap.csv", index=False)
print(cells.groupby(["region", "given_celltype", "condition"]).donor.nunique().to_string())
