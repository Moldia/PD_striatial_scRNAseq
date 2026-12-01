"""SCENIC step 2 of 4 (runs inside the aertslab/pyscenic:0.12.1 container): GRNBoost2 + cisTarget for one lineage and
one seed.  Usage: python 61b_scenic_grn_ctx.py <lineage_dir> <seed> <n_workers>

GRN: arboreto grnboost2 on the subsampled raw counts (cells_grn), TFs = allTFs_hg38 present in the data.
cisTarget: hg38 refseq_r80 mc_v10_clust gene-based rankings (500 bp up / 100 bp down and 10 kb up / 10 kb down around the
TSS) with motifs-v10nr_clust-nr.hgnc-m0.001-o0.0, modules from the adjacencies (default pySCENIC settings, as the CLI
`pyscenic ctx --mask_dropouts`), activating regulons only.
Writes <lineage_dir>/seed<seed>/{adj.tsv, regulons.csv (TF, target, weight)}.
"""
import sys
import glob
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from arboreto.algo import grnboost2
from distributed import Client, LocalCluster
from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
from pyscenic.utils import modules_from_adjacencies
from pyscenic.prune import prune2df, df2regulons

RES = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_resources")

if __name__ == "__main__":
    lin, seed, nw = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    out = lin / f"seed{seed}"
    out.mkdir(exist_ok=True)
    genes = (lin / "genes.txt").read_text().split()
    cells = (lin / "cells_grn.txt").read_text().split()
    X = sp.load_npz(lin / "counts_grn.npz").toarray()
    ex = pd.DataFrame(X, index=cells, columns=genes)
    tfs = [t for t in (RES / "allTFs_hg38.txt").read_text().split() if t in set(genes)]
    print(lin.name, "seed", seed, ex.shape, "TFs", len(tfs), flush=True)

    cluster = LocalCluster(n_workers=nw, threads_per_worker=1, memory_limit=None)
    client = Client(cluster)
    if not (out / "adj.tsv").exists():
        adj = grnboost2(ex, tf_names=tfs, seed=seed, client_or_address=client, verbose=True)
        adj.to_csv(out / "adj.tsv", sep="\t", index=False)
    adj = pd.read_csv(out / "adj.tsv", sep="\t")
    print("adjacencies", adj.shape, flush=True)

    dbs = [RankingDatabase(fname=f, name=Path(f).stem) for f in sorted(glob.glob(str(RES / "*.rankings.feather")))]
    modules = list(modules_from_adjacencies(adj, ex, rho_mask_dropouts=True))
    print("modules", len(modules), flush=True)
    df = prune2df(dbs, modules, str(RES / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"), client_or_address=client)
    regs = df2regulons(df)
    rows = [(r.transcription_factor, g, w) for r in regs for g, w in r.gene2weight.items()]
    pd.DataFrame(rows, columns=["TF", "target", "weight"]).to_csv(out / "regulons.csv", index=False)
    print("regulons", len(regs), flush=True)
    client.close(); cluster.close()
