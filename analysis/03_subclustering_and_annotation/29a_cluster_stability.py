"""Reviewer 1, comment 11: separation, stability and donor reproducibility of the astrocyte and microglia subpopulations.

Per population (astrocytes, microglia), on the stored log-expression (adata.X) used for the annotation:
 1. Embedding: the stored principal components of the original glia analysis (first 30; reproduces the silhouettes
    reported for AR1/AR2). A sample-corrected embedding (Harmony on donor x region) was tested and rejected: it
    removes donor-concentrated states such as AR1/AR2 (silhouettes ~0).
 2. Separation: silhouette per nucleus (annotated subpopulations, Harmony space; 20,000 nuclei sampled), with n nuclei.
 3. Unsupervised recovery: Leiden on the kNN graph (k = 15) over a resolution grid; adjusted Rand index (ARI) with the
    annotation; the resolution with the highest ARI is used below.
 4. Stability across subsampling (clusterboot-style): 20 random subsamples of 80% of nuclei, kNN + Leiden at the chosen
    resolution; per subsample the ARI with the annotation and, per annotated subpopulation, the best Jaccard index with any
    new cluster (Hennig 2007: >= 0.75 stable, 0.6–0.75 pattern, < 0.5 dissolved).
 5. Donor reproducibility: fraction of donors (with >= 50 nuclei of the population) in which the subpopulation has >= 10
    nuclei, by condition.
Outputs results/29_annotation_benchmark/stability_*.csv, silhouette_*.csv, donor_presence.csv, embedding_<pop>.npz
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from sklearn.metrics import silhouette_samples, adjusted_rand_score
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

GLIA = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
OUT = RESULTS / "29_annotation_benchmark"; OUT.mkdir(parents=True, exist_ok=True)
POPS = ["Astrocytes", "Microglia"]
RES = [0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2]
N_BOOT, FRAC, SEED = 20, 0.8, 0


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def leiden_labels(emb, res, seed):
    a = ad.AnnData(np.zeros((emb.shape[0], 1)), obsm={"H": emb})
    sc.pp.neighbors(a, use_rep="H", n_neighbors=15, random_state=seed)
    sc.tl.leiden(a, resolution=res, random_state=seed, flavor="igraph", n_iterations=2, directed=False)
    return a.obs.leiden.astype(str).to_numpy()


def best_jaccard(y, z):
    out = {}
    for c in np.unique(y):
        a = y == c
        out[c] = max(((a & (z == k)).sum() / (a | (z == k)).sum()) for k in np.unique(z))
    return out


def main():
    rng = np.random.default_rng(SEED)
    A = ad.read_h5ad(GLIA)
    stab, sil, pres, grid = [], [], [], []
    for pop in POPS:
        b = A[A.obs.population == pop].copy()
        y = b.obs.subpopulations.astype(str).to_numpy()
        log(f"{pop}: {b.n_obs} nuclei; {pd.Series(y).value_counts().to_dict()}")
        H = np.asarray(b.obsm["X_pca"][:, :30])          # embedding of the original analysis (reproduces its silhouettes)
        np.savez_compressed(OUT / f"embedding_{pop}.npz", H=H, y=y, sample=b.obs["sample"].astype(str).to_numpy())
        # silhouette
        idx = rng.choice(b.n_obs, min(20000, b.n_obs), replace=False)
        s = silhouette_samples(H[idx], y[idx])
        sdf = pd.DataFrame({"population": pop, "subpopulation": y[idx], "silhouette": s})
        sil.append(sdf)
        log(f"  silhouette mean {s.mean():.3f}: " + str(sdf.groupby("subpopulation").silhouette.mean().round(3).to_dict()))
        # resolution grid
        for r in RES:
            z = leiden_labels(H, r, SEED)
            grid.append(dict(population=pop, resolution=r, n_clusters=len(set(z)), ari=adjusted_rand_score(y, z)))
            log(f"  res {r}: {len(set(z))} clusters, ARI {grid[-1]['ari']:.3f}")
        g = pd.DataFrame([x for x in grid if x["population"] == pop])
        r_best = g.loc[g.ari.idxmax(), "resolution"]
        # bootstrap stability
        for k in range(N_BOOT):
            sub = rng.choice(b.n_obs, int(FRAC * b.n_obs), replace=False)
            z = leiden_labels(H[sub], r_best, SEED + k + 1)
            row = dict(population=pop, boot=k, resolution=r_best, n_clusters=len(set(z)), ari=adjusted_rand_score(y[sub], z))
            row.update({f"jaccard_{c}": v for c, v in best_jaccard(y[sub], z).items()})
            stab.append(row)
        log(f"  bootstrap ARI {np.mean([x['ari'] for x in stab if x['population'] == pop]):.3f} at resolution {r_best}")
        # donor presence
        o = b.obs.assign(sub=y)
        tot = o.groupby("Subject").size()
        ok = tot[tot >= 50].index
        cnt = pd.crosstab(o.Subject, o["sub"]).loc[ok]
        cond = o.drop_duplicates("Subject").set_index("Subject").Condition.reindex(ok)
        for c in cnt.columns:
            present = cnt[c] >= 10
            pres.append(dict(population=pop, subpopulation=c, n_nuclei=int((y == c).sum()), n_donors=len(ok),
                             frac_donors=present.mean(), frac_PD=present[cond == "PD"].mean(), frac_Control=present[cond == "Control"].mean()))
    pd.concat(sil).to_csv(OUT / "silhouette_per_nucleus.csv.gz", index=False)
    pd.DataFrame(grid).to_csv(OUT / "leiden_resolution_grid.csv", index=False)
    S = pd.DataFrame(stab); S.to_csv(OUT / "stability_bootstrap.csv", index=False)
    P = pd.DataFrame(pres); P.to_csv(OUT / "donor_presence.csv", index=False)
    J = S.filter(like="jaccard_").groupby(S.population).agg(["mean", "std"]).T
    print(J.round(3).to_string(), flush=True)
    print(P.round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
