"""Prepare inputs for covariate-aware DE (R1.9, R3 P22): MAST (primary) + edgeR pseudobulk (check).

For each cell type x region, writes to results/05_de/inputs/<celltype>_<region>/:
  counts.mtx (genes x cells, raw counts), genes.txt, cells.csv (cell covariates),
  pseudobulk_counts.csv (genes x units), units.csv (unit covariates)
Cells are capped at MAX_PER_UNIT per unit (seeded) to bound MAST runtime; pseudobulk uses ALL cells.
Genes kept if detected in >= MIN_PCT of the (capped) cells.
Covariates: condition, final_group (revised, script 03), age, sex, PMI (median-imputed, flag kept), origin (brain bank).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.io
import scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, load_metadata, glia_counts

CELLTYPES = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
MAX_PER_UNIT = 500
MIN_PCT = 0.05
OUT = RESULTS / "05_de" / "inputs"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)


def main(celltypes):
    # A subset must be a prefix of CELLTYPES: the seeded RNG is shared across cell types in this order (step 38 re-ran
    # Astrocytes alone; their subsampling equals the full run's).
    assert celltypes == CELLTYPES[:len(celltypes)], celltypes
    meta = load_metadata()
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv",
                         index_col=0)["final_group"]
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    log = []
    for ct in celltypes:
        sub = a[a.obs["population"] == ct].to_memory()
        X = glia_counts(sub)   # counts rebuilt from X (layers["counts"] wrong for oligodendrocytes, astrocytes, EpCs; step 38)
        obs = sub.obs[["Subject", "Region", "Condition", "subpopulations"]].astype(str).copy()
        obs["unit"] = obs["Subject"] + "_" + obs["Region"]
        for region in ["Putamen", "Caudate"]:
            m = (obs["Region"] == region).values
            o, Xr = obs[m].copy(), X[m]
            # pseudobulk on all cells
            units = o["unit"].values
            uniq = pd.unique(units)
            ind = sp.csr_matrix((np.ones(len(units)), (pd.Categorical(units, uniq).codes, np.arange(len(units)))),
                                shape=(len(uniq), len(units)))
            pb = (ind @ Xr).toarray()
            # capped cells for MAST
            keep = np.concatenate([RNG.permutation(np.where(units == u)[0])[:MAX_PER_UNIT] for u in uniq])
            keep.sort()
            o2, X2 = o.iloc[keep].copy(), Xr[keep]
            det = np.asarray((X2 > 0).mean(axis=0)).ravel()
            gk = det >= MIN_PCT
            genes = np.asarray(sub.var_names)[gk]
            X2 = X2[:, gk]
            o2["cdr"] = np.asarray((X2 > 0).mean(axis=1)).ravel()
            o2["libsize"] = np.asarray(X2.sum(axis=1)).ravel()
            def add_cov(df, key):
                df = df.join(meta[["age", "sex", "pmi_h", "origin"]], on="Subject")
                df["pmi_imputed"] = df["pmi_h"].isna()
                df["pmi_h"] = df["pmi_h"].fillna(meta["pmi_h"].median())
                df["final_group"] = df[key].map(groups).fillna("NA")
                return df
            o2 = add_cov(o2, "unit")
            d = OUT / f"{ct}_{region}"
            d.mkdir(parents=True, exist_ok=True)
            scipy.io.mmwrite(str(d / "counts.mtx"), sp.csr_matrix(X2.T))
            pd.Series(genes).to_csv(d / "genes.txt", index=False, header=False)
            o2.to_csv(d / "cells.csv")
            pbdf = pd.DataFrame(pb.T, index=sub.var_names, columns=uniq)
            pbdf = pbdf.loc[pbdf.sum(axis=1) > 0]
            pbdf.to_csv(d / "pseudobulk_counts.csv.gz")
            u = o.drop_duplicates("unit").set_index("unit")[["Subject", "Region", "Condition"]]
            u["n_cells"] = pd.Series(units).value_counts().reindex(u.index).values
            u = add_cov(u.reset_index(), "unit").set_index("unit")
            u.to_csv(d / "units.csv")
            log.append(dict(celltype=ct, region=region, n_cells_total=int(m.sum()), n_cells_mast=len(o2),
                            n_genes_mast=int(gk.sum()), n_units=len(uniq),
                            groups=o2.drop_duplicates("unit")["final_group"].value_counts().to_dict()))
            print(log[-1], flush=True)
    log = pd.DataFrame(log)
    if celltypes != CELLTYPES and (OUT / "inputs_summary.csv").exists():
        old = pd.read_csv(OUT / "inputs_summary.csv")
        log = pd.concat([log, old[~old.celltype.isin(celltypes)]]).set_index("celltype").loc[CELLTYPES].reset_index()
    log.to_csv(OUT / "inputs_summary.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1:] or CELLTYPES)   # optional cell types (prefix of CELLTYPES), e.g. "Astrocytes"
