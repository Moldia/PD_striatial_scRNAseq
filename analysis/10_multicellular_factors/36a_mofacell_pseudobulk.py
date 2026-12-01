"""Pseudobulk views for MOFAcell (Reviewer 1, comment 15: multicellular programs; requested by Sergio 2026-10-21).

One view per cell population (snRNA-seq glia and non-neuronal cells): sum of raw counts of all nuclei of the population
in each donor x region unit, keeping units with >= MIN_CELLS nuclei of that population. Populations with fewer than
MIN_UNITS such units (lymphocytes, ependymal cells) are not used as views.
Output: results/36_mofacell/pseudobulk_<population>.h5ad (units x genes, raw counts; obs = unit covariates, n_cells).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, glia_counts

VIEWS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs", "Vascular", "PM", "Fibroblasts"]
MIN_CELLS, MIN_UNITS = 10, 40
OUT = RESULTS / "36_mofacell"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    pop = a.obs["population"].astype(str).values
    for v in VIEWS:
        idx = np.where(pop == v)[0]
        sub = a[idx].to_memory()
        X = glia_counts(sub)   # counts rebuilt from X (layers["counts"] wrong for oligodendrocytes, astrocytes, EpCs; step 38)
        units = (sub.obs["Subject"].astype(str) + "_" + sub.obs["Region"].astype(str)).values
        uniq = pd.unique(units)
        ind = sp.csr_matrix((np.ones(len(units)), (pd.Categorical(units, uniq).codes, np.arange(len(units)))),
                            shape=(len(uniq), len(units)))
        pb = sp.csr_matrix(ind @ X)
        n = pd.Series(units).value_counts().reindex(uniq).values
        obs = (sub.obs.assign(unit=units)[["unit", "Subject", "Region", "Condition"]].astype(str)
               .drop_duplicates("unit").set_index("unit").loc[uniq])
        obs["n_cells"] = n
        keep = n >= MIN_CELLS
        p = ad.AnnData(pb[keep], obs=obs[keep], var=pd.DataFrame(index=sub.var_names.astype(str)))
        assert keep.sum() >= MIN_UNITS, (v, keep.sum())
        p.write_h5ad(OUT / f"pseudobulk_{v}.h5ad")
        print(v, "cells", len(idx), "units", int(keep.sum()), "of", len(uniq), flush=True)


if __name__ == "__main__":
    main()
