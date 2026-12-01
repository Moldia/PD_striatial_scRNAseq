"""SCENIC regulon analysis (Methods "Transcription Factors Analysis"; Results: AR2 / M1 regulons), step 1 of 4: inputs.

No SCENIC output of the original submission survives (sc_exploration/juanma_original_code/notebooks/
Astrocytes_GRNs_Analysis.ipynb: astrocytes only, loom never saved; its expression input was subset to the TF genes, which
would leave only TFs as candidate targets). Re-run from scratch for three lineages: Astrocytes, Microglia and
Oligodendroglia (Oligodendrocytes + OPCs; the UPR program includes PDAOs and PDAOPCs).

Per lineage:
  - raw counts of all nuclei (common.glia_counts: rebuilt from X for Oligodendrocytes/Astrocytes/EpCs, CHANGELOG 2026-10-21)
  - genes detected in >= 1% of the lineage's nuclei
  - GRN subsample: up to 1,500 nuclei per subpopulation, drawn with weights 1 / (nuclei of that subpopulation in the
    donor x region unit) so that no single sample dominates (seed 0); GRNBoost2 is run on it, AUCell on all nuclei.
Writes DATA/scenic_revision/<lineage>/{counts_grn.npz, cells_grn.txt, counts_all.npz, cells_all.txt, genes.txt, obs_all.csv}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import DATA, GLIA_H5AD, glia_counts

OUT = DATA / "scenic_revision"
LINEAGES = {"Astrocytes": ["Astrocytes"], "Microglia": ["Microglia"], "Oligodendroglia": ["Oligodendrocytes", "OPCs"]}
CAP, MIN_FRAC, SEED = 1500, 0.01, 0

A = ad.read_h5ad(GLIA_H5AD, backed="r")
print(A, flush=True)
for lin, pops in LINEAGES.items():
    o = OUT / lin
    o.mkdir(parents=True, exist_ok=True)
    mask = A.obs["population"].astype(str).isin(pops).values
    sub = A[mask].to_memory()
    C = glia_counts(sub).tocsr()
    det = np.asarray((C > 0).mean(0)).ravel()
    keep = det >= MIN_FRAC
    C = C[:, keep]
    genes = sub.var_names[keep]
    obs = sub.obs[["Subject", "Region", "Condition", "population", "subpopulations"]].copy()
    obs["unit"] = obs.Subject.astype(str) + "_" + obs.Region.astype(str)
    # weighted subsample for GRN inference
    rng = np.random.default_rng(SEED)
    pick = []
    for sp_, d in obs.groupby("subpopulations", observed=True):
        idx = np.where(obs.subpopulations.values == sp_)[0]
        if len(idx) <= CAP:
            pick.append(idx); continue
        w = 1.0 / obs.iloc[idx].groupby("unit", observed=True)["unit"].transform("size").values
        pick.append(rng.choice(idx, CAP, replace=False, p=w / w.sum()))
    pick = np.sort(np.concatenate(pick))
    sp.save_npz(o / "counts_all.npz", C.astype(np.float32))
    sp.save_npz(o / "counts_grn.npz", C[pick].astype(np.float32))
    (o / "genes.txt").write_text("\n".join(genes) + "\n")
    (o / "cells_all.txt").write_text("\n".join(sub.obs_names) + "\n")
    (o / "cells_grn.txt").write_text("\n".join(sub.obs_names[pick]) + "\n")
    obs.to_csv(o / "obs_all.csv")
    print(lin, "cells", sub.n_obs, "genes", int(keep.sum()), "grn cells", len(pick),
          obs.iloc[pick].subpopulations.value_counts().to_dict(), flush=True)
    del sub, C
