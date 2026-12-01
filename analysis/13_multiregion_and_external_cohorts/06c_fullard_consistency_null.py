"""Null model for intra-donor cross-region consistency in the Fullard multiregion data (R2.4a/b).

Question: is the high donor-level consistency of UPR/Reactive scores across regions specific to the programmes, or would
any gene set show it (donor-level technical quality, e.g. RNA integrity)? For astrocytes and microglia we score N_RAND
random gene sets matched to each module's size (scanpy control-gene binning handles expression matching), compute the
mean cross-region Spearman of donor z-scores, and compare with the real module.
Output: results/06_external/summary/fullard_consistency_null.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA, MODULES_SC

N_RAND = 50
RNG = np.random.default_rng(0)


def consistency(obs, col):
    u = obs.groupby(["donor_id", "tissue"])[col].mean().reset_index()
    u["z"] = u.groupby("tissue")[col].transform(lambda v: (v - v.mean()) / v.std())
    piv = u.pivot(index="donor_id", columns="tissue", values="z")
    rs = []
    regs = list(piv.columns)
    for i, a in enumerate(regs):
        for b in regs[i + 1:]:
            x = piv[[a, b]].dropna()
            if len(x) > 5:
                rs.append(stats.spearmanr(x[a], x[b])[0])
    return float(np.mean(rs))


def main():
    rows = []
    for ct, f, mods in [("Astrocytes", "astro_with_modules.h5ad", {"upr": 1, "reactive": 3}),
                        ("Microglia", "micro_with_modules.h5ad", {"upr": 9, "reactive": 5})]:
        a = ad.read_h5ad(DATA / "multiregion_sc" / f)
        if float(a.X[:500].max()) > 50:
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        sub = "astrocytes" if ct == "Astrocytes" else "microglia"
        for name, num in mods.items():
            genes = [g for g in pd.read_csv(MODULES_SC / sub / f"module{num}.csv")["Gene"] if g in a.var_names]
            sc.tl.score_genes(a, genes, score_name="real", random_state=0)
            real = consistency(a.obs, "real")
            null = []
            for i in range(N_RAND):
                rg = list(RNG.choice(a.var_names, size=len(genes), replace=False))
                sc.tl.score_genes(a, rg, score_name="rand", random_state=i)
                null.append(consistency(a.obs, "rand"))
            null = np.array(null)
            rows.append(dict(celltype=ct, module=name, n_genes=len(genes), real_mean_rho=real,
                             null_mean=null.mean(), null_sd=null.std(), null_q95=np.quantile(null, 0.95),
                             empirical_p=(1 + (null >= real).sum()) / (1 + N_RAND)))
            print(rows[-1], flush=True)
    out = RESULTS / "06_external" / "summary"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "fullard_consistency_null.csv", index=False)


if __name__ == "__main__":
    main()
