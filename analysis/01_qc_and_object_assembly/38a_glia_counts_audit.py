"""38a. Audit of layers['counts'] in the glia object and corrected oligodendrocyte counts (CHANGELOG 2026-10-21).

In complete_glia_with_patient_groups.h5ad, layers['counts'] of the oligodendrocytes does not belong to their X (counts:
MBP/PLP1 ~0, TH/GAD1/PECAM1 high; X: MBP/PLP1/MOBP/ST18 high). X = log1p(normalize_total(counts)) is the matrix the
subpopulations were annotated on, so integer counts are rebuilt from X per nucleus (common.counts_from_lognorm).

Per population (and per population x Batch) this script compares the counts rebuilt from X with layers['counts']:
share of nuclei whose two count vectors are identical, ratio of nucleus totals, correlation of gene means, and the
means of lineage markers. It writes the rebuilt oligodendrocyte counts as a new file (the original h5ad is not touched):
  DATA/complete_glia_oligodendrocytes_counts_from_X.h5ad   (X = integer counts, obs/var of the glia object)
  results/38_counts_audit/{population_agreement,population_batch_agreement,marker_means}.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, DATA, RESULTS, counts_from_lognorm  # noqa: E402

OUT = RESULTS / "38_counts_audit"
OUT.mkdir(parents=True, exist_ok=True)
OLIGO_COUNTS = DATA / "complete_glia_oligodendrocytes_counts_from_X.h5ad"
MARKERS = ["MBP", "PLP1", "MOBP", "ST18", "AQP4", "GFAP", "P2RY12", "CSF1R", "PDGFRA", "TH", "GAD1", "PECAM1"]


def agreement(R, C):
    """R, C: csr counts (cells x genes). Row-wise identity, totals ratio, gene-mean correlation."""
    D = (R - C).tocsr()
    D.eliminate_zeros()
    same = np.diff(D.indptr) == 0
    tr, tc = np.asarray(R.sum(1)).ravel(), np.asarray(C.sum(1)).ravel()
    ratio = tc / np.maximum(tr, 1)
    mr, mc = np.log1p(np.asarray(R.mean(0)).ravel()), np.log1p(np.asarray(C.mean(0)).ravel())
    return dict(n_cells=R.shape[0], share_identical=same.mean(), median_total_rebuilt=np.median(tr),
                median_total_layer=np.median(tc), ratio_layer_to_rebuilt_q05=np.quantile(ratio, 0.05),
                ratio_layer_to_rebuilt_median=np.median(ratio), ratio_layer_to_rebuilt_q95=np.quantile(ratio, 0.95),
                gene_mean_pearson=np.corrcoef(mr, mc)[0, 1]), same


def main():
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    assert a.obs_names.is_unique
    pops = a.obs["population"].astype(str).values
    names = [g for g in MARKERS if g in a.var_names]
    gi = [a.var_names.get_loc(g) for g in names]
    rows, brows, mrows = [], [], []
    for p in sorted(pd.unique(pops)):
        sub = a[np.where(pops == p)[0]].to_memory()
        R, dev = counts_from_lognorm(sub.X)
        C = sp.csr_matrix(sub.layers["counts"], dtype=np.float32)
        r, same = agreement(R, C)
        rows.append(dict(population=p, max_dev_from_integer=dev, **r))
        print(rows[-1], flush=True)
        for b, ix in sub.obs.groupby(sub.obs["Batch"].astype(str), observed=True).indices.items():
            brows.append(dict(population=p, batch=b, n_cells=len(ix), share_identical=same[ix].mean()))
        for kind, M in [("rebuilt_from_X", R), ("layer_counts", C)]:
            mrows.append(dict(population=p, matrix=kind, **dict(zip(names, np.asarray(M[:, gi].mean(0)).ravel()))))
        if p == "Oligodendrocytes":
            o = ad.AnnData(R, obs=sub.obs.copy(), var=sub.var.copy())
            o.uns["provenance"] = (f"counts rebuilt from X of {GLIA_H5AD.name} by analysis/01_qc_and_object_assembly/38a_glia_counts_audit.py "
                                   f"(expm1(X) / per-nucleus minimum; max deviation from integer {dev:.4g})")
            o.write_h5ad(OLIGO_COUNTS, compression="gzip")
            print("wrote", OLIGO_COUNTS, o.shape, flush=True)
        del sub, R, C
    pd.DataFrame(rows).to_csv(OUT / "population_agreement.csv", index=False)
    pd.DataFrame(brows).to_csv(OUT / "population_batch_agreement.csv", index=False)
    pd.DataFrame(mrows).to_csv(OUT / "marker_means.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string(), flush=True)
    print(pd.DataFrame(brows).round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
