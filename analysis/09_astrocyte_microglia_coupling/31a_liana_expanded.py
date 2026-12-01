"""31a. Expanded cell-cell communication analysis (R1.16, R1.17).

The original analysis ran LIANA on the whole dataset and then looked only at AR2 <-> M1. Here LIANA (rank_aggregate,
consensus resource, expr_prop 0.3, min_cells 100, as in the Methods of the manuscript) is run for every pair of the
36 glial and non-neuronal subpopulations, separately in PD and in control donors, and in the donor groups of the
revision (UPR-high, Reactive, other). Cells are capped per subpopulation within each run (CAP, seeded) so that groups of
very different sizes enter with comparable weight.

Run: python 31a_liana_expanded.py <all|PD|Control|group_UPR|group_Reactive|group_Other|all_expr0.1>   (liana environment)
Output: results/31_cell_communication/liana_<run>.csv.gz   (one row per sender, target, ligand, receptor)
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import liana as li

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, glia_counts  # noqa: E402

OUT = RESULTS / "31_cell_communication"
OUT.mkdir(parents=True, exist_ok=True)
CAP = 1500
MIN_CELLS = 100
EXPR_PROP = 0.3
N_PERMS = 100
RNG = np.random.default_rng(3)


def run(a, mask, name, cap=CAP):
    obs = a.obs
    idx = np.where(mask)[0]
    keep = []
    for sp_, g in obs.iloc[idx].groupby("subpopulations", observed=True):
        ii = g.index.values
        pos = idx[np.isin(obs.index.values[idx], ii)]
        keep.append(RNG.permutation(pos)[:cap])
    keep = np.sort(np.concatenate(keep))
    s = a[keep].copy()
    s.obs["subpopulations"] = s.obs["subpopulations"].astype(str).astype("category")
    t0 = time.time()
    li.mt.rank_aggregate(s, groupby="subpopulations", resource_name="consensus", expr_prop=EXPR_PROP,
                         min_cells=MIN_CELLS, n_perms=N_PERMS, use_raw=False, verbose=False, seed=7, n_jobs=8)
    res = s.uns["liana_res"].copy()
    res.to_csv(OUT / f"liana_{name}.csv.gz", index=False)
    n_sig = int(((res["specificity_rank"] < 0.05) & (res["magnitude_rank"] < 0.05)).sum())
    print(f"{name}: {s.n_obs} cells, {s.obs['subpopulations'].nunique()} groups, {len(res)} rows, "
          f"{n_sig} interactions at spec/mag < 0.05, {time.time() - t0:.0f}s", flush=True)
    return res


def main(which):
    a = ad.read_h5ad(GLIA_H5AD)
    a.X = glia_counts(a)   # counts rebuilt from X (layers["counts"] wrong for oligodendrocytes, astrocytes, EpCs; step 38)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.obs["unit"] = a.obs["Subject"].astype(str) + "_" + a.obs["Region"].astype(str)
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)["final_group"]
    a.obs["final_group"] = a.obs["unit"].map(groups).fillna("NA").values
    cond = a.obs["Condition"].astype(str).values
    fg = a.obs["final_group"].values
    global EXPR_PROP
    if which == "all":
        run(a, np.ones(a.n_obs, bool), "all")
    elif which in ("PD", "Control"):
        run(a, cond == which, which)
    elif which.startswith("group_"):
        run(a, fg == which.split("_")[1], which)
    elif which == "all_expr0.1":
        EXPR_PROP = 0.1   # sensitivity: more permissive expression threshold on the whole dataset
        run(a, np.ones(a.n_obs, bool), "all_expr0.1")


if __name__ == "__main__":
    main(sys.argv[1])
