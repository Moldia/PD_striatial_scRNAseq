"""Per-cell UPR / Reactive module scores for astrocytes and microglia (input for script 03, schemes S5/S6).

Uses the same snRNA Hotspot module gene lists and the same scanpy `score_genes` call as
analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb (multiregion analysis), so the striatal and
multiregion classifications are directly comparable. Scores are computed within each cell type.
Output: results/02_cell_scores/glia_astro_micro_cell_scores.parquet (obs + scores, no expression).
"""
import sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, MODULES, MODULES_SC, CELL_SCORES, glia_counts

CELL_SCORES.parent.mkdir(parents=True, exist_ok=True)


def module_genes(celltype, num):
    sub = "astrocytes" if celltype == "Astrocytes" else "microglia"
    return pd.read_csv(MODULES_SC / sub / f"module{num}.csv")["Gene"].tolist()


def main():
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    out, report = [], []
    for ct, mods in MODULES.items():
        sub = a[a.obs["population"] == ct].to_memory()
        print(ct, sub.shape, flush=True)
        todo = {"upr": mods["upr"], "reactive": mods["reactive"]}
        todo.update({f"upr_m{n}": n for n in mods["upr_alt"]})
        todo.update({f"reactive_m{n}": n for n in mods["reactive_alt"]})
        for name, num in todo.items():
            genes = module_genes(ct, num)
            present = [g for g in genes if g in sub.var_names]
            sc.tl.score_genes(sub, present, score_name=f"score_{name}", random_state=0)
            report.append(dict(celltype=ct, score=name, module=num, n_genes=len(genes), n_present=len(present)))
        cols = ["Subject", "Region", "Condition", "Sex", "Age", "Origin", "Batch", "sample",
                "population", "subpopulations"] + [c for c in sub.obs.columns if c.startswith("score_")]
        df = sub.obs[cols].copy()
        counts = glia_counts(sub)   # counts rebuilt from X for oligodendrocytes, astrocytes, EpCs (layers["counts"] is wrong for them; step 38)
        df["n_counts"] = np.asarray(counts.sum(axis=1)).ravel()
        df["n_genes"] = np.asarray((counts > 0).sum(axis=1)).ravel()
        out.append(df)
    res = pd.concat(out)
    res["Subject"] = res["Subject"].astype(str)
    res["unit"] = res["Subject"] + "_" + res["Region"].astype(str)
    for c in res.columns:
        if str(res[c].dtype) == "category":
            res[c] = res[c].astype(str)
    res.to_parquet(CELL_SCORES)
    pd.DataFrame(report).to_csv(CELL_SCORES.parent / "module_gene_overlap.csv", index=False)
    print(pd.DataFrame(report).to_string(), flush=True)


if __name__ == "__main__":
    main()
