"""Score every gene set of 35a on pseudobulk (donor x region) z-scores in one dataset, exactly as script 16 scores its modules.
Usage: python 35b_score_genesets.py <dataset>  ->  results/35_alt_reactivity/<dataset>__geneset_unit_scores.csv (long)"""
import sys
import json
import importlib
from pathlib import Path
import numpy as np
import pandas as pd
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
m16 = importlib.import_module("16_module_consistency_and_reactive")
from common import RESULTS
OUT = RESULTS / "35_alt_reactivity"
dataset = sys.argv[1]
GS = json.load(open(OUT / "genesets.json"))
tabs, cov = [], []
for ct in ["Astrocytes", "Microglia"]:
    X, var, obs = m16.load(dataset, ct); var = pd.Index(var)
    P, meta = m16.pseudobulk(X, obs)
    expressed = P.mean(0) > 1          # log2-CPM > 1 on average, as in the other analyses
    Pz = (P - P.mean(0)) / (P.std(0) + 1e-9)
    for name, d in GS[ct].items():
        idx = [var.get_loc(g) for g in dict.fromkeys(d["genes"]) if g in var and expressed[var.get_loc(g)]]
        cov.append(dict(dataset=dataset, celltype=ct, geneset=name, family=d["family"], n_genes=len(set(d["genes"])), n_used=len(idx)))
        if len(idx) < 5 or meta.condition.nunique() < 2: continue
        tabs.append(pd.DataFrame({"dataset": dataset, "celltype": ct, "geneset": name, "family": d["family"], "unit": meta.index, "condition": meta.condition.values,
                                  "region": meta.region.values, "score_z": Pz[:, idx].mean(1)}))
pd.concat(tabs).to_csv(OUT / f"{dataset}__geneset_unit_scores.csv", index=False)
pd.DataFrame(cov).to_csv(OUT / f"{dataset}__geneset_coverage.csv", index=False)
print(dataset, "done", len(tabs))
