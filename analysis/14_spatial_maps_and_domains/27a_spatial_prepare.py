"""27a. Cache for the spatial multipanel figure (R1.7): coordinates, labels and glial expression of the Xenium object.

The Xenium object (2.3 M cells, 366 genes) is too large to open for every plot. This step reads it once and writes
  results/27_spatial_multipanel/cells.parquet   one row per cell: replicate, x, y, population (level_2), subtype (level_3,
                                                labels harmonised to the manuscript), domain, in_glia
  results/27_spatial_multipanel/expr_glia.npz   log1p library-size-normalised expression of astrocytes and microglia
                                                (float16; rows = cells with in_glia, genes = the 366 panel genes)
  results/27_spatial_multipanel/replicates.csv  replicate-level table: sample, region, condition, spatial donor group

Normalisation: raw counts (layers['raw']) divided by the cell's total panel counts, multiplied by the median total of the
glial cells, log1p. adata.X holds scaled values (negative entries) and is not suitable for colouring maps.

Spatial donor groups (Fig. 4A-C) are the Leiden clusters of the GloScope sample graph stored in adata_sample.h5ad; the
names follow 5_patient_representation_&_visualization/5_2_module_deg_analysis.ipynb (0 Homeostatic 1, 1 Reactive,
2 Homeostatic 2, 3 UPR-high), which agree with the subtype composition of each cluster (see 27_spatial_multipanel.py).
"""
import sys
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
import anndata as ad
from pathlib import Path

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA  # noqa: E402

OUT = RESULTS / "27_spatial_multipanel"
OUT.mkdir(parents=True, exist_ok=True)
H5AD = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
LABELS = {"ARP": "ARPs", "WMA": "WMAs", "MH-HSP": "MH_HSP"}          # Xenium spelling -> manuscript spelling
SPATIAL_GROUP = {"0": "Homeostatic 1", "1": "Reactive", "2": "Homeostatic 2", "3": "UPR-high"}
GLIA = ["Astrocytes", "Microglia"]


def main():
    a = ad.read_h5ad(H5AD, backed="r")
    o = a.obs
    xy = np.asarray(a.obsm["spatial"], dtype="float32")
    cells = pd.DataFrame({
        "replicate": o["replicate"].astype(str).values, "x": xy[:, 0], "y": xy[:, 1],
        "population": o["level_2"].astype(str).values,
        "subtype": o["level_3"].astype(str).replace(LABELS).values,
        "domain": o["domain_annotated"].astype(str).values,
        "cell_class": o["cell class"].astype(str).values,
    }, index=o.index.astype(str))
    cells["in_glia"] = cells["population"].isin(GLIA)
    genes = list(a.var_names)
    print(cells.shape, cells["in_glia"].sum(), "glial cells", flush=True)

    # replicate table: spatial donor group per replicate (adata_sample.h5ad), condition from the object
    s = ad.read_h5ad(DATA / "adata_sample.h5ad").obs
    rep = pd.DataFrame({"sample": s["sample"].astype(str), "region": s["region"].astype(str),
                        "condition": s["Disease"].astype(str).map({"PD": "PD", "control": "Control"}),
                        "cohort_group": s["group"].astype(str), "leiden": s["leiden"].astype(str)})
    rep["spatial_group"] = rep["leiden"].map(SPATIAL_GROUP)
    rep["region"] = rep["region"].map({"C": "Caudate", "P": "Putamen"})
    rep.index.name = "replicate"
    rep.to_csv(OUT / "replicates.csv")

    # expression of glial cells from the raw layer (read the CSR arrays once; 64 GB is enough)
    with h5py.File(H5AD, "r") as f:
        g = f["layers/raw"]
        indptr = g["indptr"][:]
        data, indices = g["data"][:], g["indices"][:]
    X = sp.csr_matrix((data, indices, indptr), shape=(len(cells), len(genes)))
    del data, indices
    total = np.asarray(X.sum(axis=1)).ravel()
    gi = np.where(cells["in_glia"].values)[0]
    Xg = X[gi]
    tg = total[gi]
    target = np.median(tg[tg > 0])
    Xg = sp.diags(target / np.where(tg > 0, tg, 1.0)) @ Xg
    Xg = Xg.tocsr()
    Xg.data = np.log1p(Xg.data)
    dense = Xg.toarray().astype("float16")
    np.savez_compressed(OUT / "expr_glia.npz", expr=dense, genes=np.array(genes), cell_idx=gi, target_sum=target)
    cells["total_counts"] = total
    cells.to_parquet(OUT / "cells.parquet")
    print("expr", dense.shape, "target_sum", target, flush=True)


if __name__ == "__main__":
    main()
