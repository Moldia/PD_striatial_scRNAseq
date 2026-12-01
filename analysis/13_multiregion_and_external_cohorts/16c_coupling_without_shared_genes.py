"""Astrocyte-microglia coupling (P2) after removing genes that the astrocyte and microglial modules of the same program share.
The astrocyte and microglial modules are different gene sets, but not disjoint: UPR m1 and m9 share 30 genes (mostly heat-shock/chaperone,
e.g. HSP90AA1, HSP90AB1, DNAJB1), Reactive m22 and m5 share 2 genes (and m3 and m5 share 6). Shared genes can couple the two scores
trivially, and the random-gene-set null (script 16b) has no shared genes. Here the real coupling is recomputed with shared genes removed
from BOTH modules and compared with the existing random null.
Usage: python 16c_coupling_without_shared_genes.py <dataset>   ->  results/16_module_consistency/<dataset>__coupling_unique_genes.csv
"""
import sys
import importlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
m16 = importlib.import_module("16_module_consistency_and_reactive")
PROG = {"UPR": {"Astrocytes": 1, "Microglia": 9}, "Reactive (m22/m5)": {"Astrocytes": 22, "Microglia": 5}, "Reactive (m3/m5)": {"Astrocytes": 3, "Microglia": 5}}
dataset = sys.argv[1]
pb = {}
for ct in ["Astrocytes", "Microglia"]:
    X, var, obs = m16.load(dataset, ct)
    var = pd.Index(var)
    P, meta = m16.pseudobulk(X, obs)
    pb[ct] = pd.DataFrame((P - P.mean(0)) / (P.std(0) + 1e-9), index=meta.index, columns=var)
rows = []
for prog, mods in PROG.items():
    ga = [g for g in m16.module_genes("Astrocytes", mods["Astrocytes"]) if g in pb["Astrocytes"].columns]
    gm = [g for g in m16.module_genes("Microglia", mods["Microglia"]) if g in pb["Microglia"].columns]
    shared = set(ga) & set(gm)
    for label, A, M in [("all genes", ga, gm), ("shared genes removed", [g for g in ga if g not in shared], [g for g in gm if g not in shared])]:
        a = pb["Astrocytes"][A].mean(1); m = pb["Microglia"][M].mean(1); idx = a.index.intersection(m.index)
        r, p = stats.spearmanr(a[idx], m[idx])
        rows.append(dict(dataset=dataset, program=prog, genes=label, n_shared_removed=len(shared) if label != "all genes" else 0, n_astro=len(A), n_micro=len(M), n_units=len(idx), rho=r, p_raw=p))
R = pd.DataFrame(rows)
nf = m16.OUT / f"{dataset}__random_nulls.csv"
if nf.exists():
    N = pd.read_csv(nf); N = N[(N.kind == "random") & N.stat.str.startswith("P2 coupling")]
    for i, r in R.iterrows():
        key = "P2 coupling UPR" if r.program == "UPR" else "P2 coupling Reactive"
        nv = N[N.stat == key].value.values
        R.loc[i, "null_mean"] = nv.mean(); R.loc[i, "p_vs_null"] = (1 + (nv >= r.rho).sum()) / (1 + len(nv))
R.to_csv(m16.OUT / f"{dataset}__coupling_unique_genes.csv", index=False)
print(R.round(3).to_string())
