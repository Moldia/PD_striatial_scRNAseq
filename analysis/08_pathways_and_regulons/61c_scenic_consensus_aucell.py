"""SCENIC step 3 of 4 (inside the pyscenic container): consensus regulons across seeds and AUCell on all nuclei.
Usage: python 61c_scenic_consensus_aucell.py <lineage_dir> <n_workers>

Consensus (GRNBoost2 is stochastic): a TF regulon is kept if it was recovered in >= 2 of the 3 seeds; its targets are
the genes present in >= 2 of those seeds' versions of the regulon (TF itself always included); regulons with < 10
targets are dropped. AUCell (pySCENIC defaults: top 5% of the ranking, seed 0) on the raw counts of all nuclei of the
lineage.  Writes <lineage_dir>/{consensus_regulons.csv, auc.csv.gz}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from ctxcore.genesig import GeneSignature
from pyscenic.aucell import aucell

if __name__ == "__main__":
    lin, nw = Path(sys.argv[1]), int(sys.argv[2])
    runs = sorted(lin.glob("seed*/regulons.csv"))
    assert len(runs) == 3, runs
    R = pd.concat([pd.read_csv(f).assign(run=f.parent.name) for f in runs])
    tf_runs = R.groupby("TF").run.nunique()
    keep_tf = tf_runs[tf_runs >= 2].index
    t = R[R.TF.isin(keep_tf)].groupby(["TF", "target"]).agg(n_runs=("run", "nunique"), weight=("weight", "mean"))
    t = t[t.n_runs >= 2].reset_index()
    sizes = t.groupby("TF").size()
    t = t[t.TF.isin(sizes[sizes >= 10].index)]
    t.to_csv(lin / "consensus_regulons.csv", index=False)
    print(lin.name, "TFs per run", R.groupby("run").TF.nunique().to_dict(), "consensus", t.TF.nunique(), flush=True)

    sigs = [GeneSignature(name=f"{tf}(+)", gene2weight=dict(zip(d.target, d.weight)) | {tf: 1.0})
            for tf, d in t.groupby("TF")]
    genes = (lin / "genes.txt").read_text().split()
    cells = (lin / "cells_all.txt").read_text().split()
    X = sp.load_npz(lin / "counts_all.npz").tocsr()
    parts = []
    step = 20000
    for i in range(0, X.shape[0], step):
        ex = pd.DataFrame(X[i:i + step].toarray(), index=cells[i:i + step], columns=genes)
        parts.append(aucell(ex, sigs, num_workers=nw, seed=0))
        print("aucell", i + len(ex), "/", X.shape[0], flush=True)
    pd.concat(parts).to_csv(lin / "auc.csv.gz")
