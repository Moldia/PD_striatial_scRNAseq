"""Light per-cell Xenium table for manuscript Fig. 1F-H (spatial maps, domain composition per sample, cell types per
domain): replicate, region, PD status, level_2 population, annotated domain (the 7 domains of the manuscript text:
striatal grey matter, white matter, vasculature-rich region, lateral ventricle, non-striatal grey matter, D1D2-rich
region, unassigned) and spatial coordinates (obsm['spatial'], micrometres).
Output results/50_fig1fgh/xenium_cells.parquet.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

XEN_H5AD = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
OUT = RESULTS / "50_fig1fgh"; OUT.mkdir(parents=True, exist_ok=True)
COLS = ["replicate", "sample", "region", "Disease", "level_2", "domain_annotated"]


def read_col(g):
    if isinstance(g, h5py.Group):
        return pd.Categorical.from_codes(g["codes"][:], g["categories"].asstr()[:])
    return g.asstr()[:] if h5py.check_string_dtype(g.dtype) else g[:]


def main():
    with h5py.File(XEN_H5AD, "r") as h:
        x = pd.DataFrame({k: read_col(h["obs"][k]) for k in COLS})
        xy = h["obsm"]["spatial"][:].astype(np.float32)
    x["x"], x["y"] = xy[:, 0], xy[:, 1]
    x.to_parquet(OUT / "xenium_cells.parquet")
    print(x.shape, x["replicate"].nunique(), "replicates")
    print(x.groupby("replicate", observed=True)[["x", "y"]].agg(["min", "max"]).head())


if __name__ == "__main__":
    main()
