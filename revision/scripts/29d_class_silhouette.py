"""Reviewer 1, comment 11: silhouette of the major cell classes (all glial and non-neuronal populations) in the same
stored principal component space as the subpopulation silhouettes of 29a (first 30 components; 3,000 nuclei sampled
per class), to put the subpopulation values in context.
Output results/29_annotation_benchmark/silhouette_major_classes.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from sklearn.metrics import silhouette_samples
sys.path.insert(0, str(Path(__file__).parent))
from common import RESULTS, GLIA_H5AD

OUT = RESULTS / "29_annotation_benchmark"
A = ad.read_h5ad(GLIA_H5AD, backed="r")
y = A.obs.population.astype(str).to_numpy(); E = np.asarray(A.obsm["X_pca"][:, :30])
rng = np.random.default_rng(0)
idx = np.concatenate([rng.choice(np.where(y == c)[0], min(3000, (y == c).sum()), replace=False) for c in np.unique(y)])
s = silhouette_samples(E[idx], y[idx])
D = pd.DataFrame({"population": y[idx], "silhouette": s}).groupby("population").silhouette.agg(["mean", "median", "size"]).sort_values("mean")
D.to_csv(OUT / "silhouette_major_classes.csv")
print(D.round(3).to_string(), flush=True)
