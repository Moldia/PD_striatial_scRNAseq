"""
Follow-up to 6_xenium_panel_sufficiency_run.py: unsupervised cluster-separability check.

Computes silhouette scores for the 26 glial subtypes using (A) the ORIGINAL stored
PCA embedding (obsm['X_pca'], computed from however the object was originally processed
for single-cell clustering -- i.e. genuinely "all genes, processed the normal way") vs
(B) a freshly computed PCA embedding using ONLY the 366 Xenium panel genes, normalized
the same way as the restriction experiment.

Unlike the supervised classification restriction experiment, silhouette score does not
involve donors, cross-validation, or a classifier at all -- it purely measures how
well-separated the label groups are in expression space. This is meant to disambiguate
whether the low F1 seen for some subtypes (esp. astrocyte reactive substates AR1/AR2/
ARPs/WMAs/A0/SVZCs/ECs) reflects genuine lack of separability (continuum) vs a
donor-generalization or classifier-specific issue.

Light enough to run interactively/locally (subsampled pairwise silhouette), no SLURM needed.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_samples, silhouette_score
from sklearn.preprocessing import StandardScaler

GLIA_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

LABEL_COL = "subpopulations"
GLIAL_POPULATIONS = ["Oligodendrocytes", "Astrocytes", "OPCs", "Microglia", "EpCs"]
MAX_CELLS_PER_CLASS = 500  # stratified subsample cap, shared across both embeddings (paired comparison)
RANDOM_STATE = 0
N_PCS = 50
TARGET_SUM = 1e4


def normalize_log1p(mat, target_sum=TARGET_SUM):
    mat = sp.csr_matrix(mat, dtype=np.float32)
    counts_per_cell = np.asarray(mat.sum(axis=1)).ravel()
    counts_per_cell[counts_per_cell == 0] = 1.0
    scale = target_sum / counts_per_cell
    mat = mat.multiply(scale[:, None]).tocsr()
    mat.data = np.log1p(mat.data)
    return mat


def main():
    print("Loading snRNA-seq glia reference...", flush=True)
    adata = sc.read(GLIA_PATH)
    adata.var_names_make_unique()

    common_genes = pd.read_csv(f"{OUT_DIR}/common_genes.csv")["gene"].tolist()

    adata = adata[adata.obs["population"].isin(GLIAL_POPULATIONS)].copy()
    adata.obs[LABEL_COL] = adata.obs[LABEL_COL].astype(str)
    print(f"Glial cells: {adata.n_obs}, subtypes: {adata.obs[LABEL_COL].nunique()}", flush=True)

    # stratified subsample, shared across both embeddings for a fair paired comparison
    rng = np.random.default_rng(RANDOM_STATE)
    idx_all = np.arange(adata.n_obs)
    y_all = adata.obs[LABEL_COL].to_numpy()
    sub_idx = []
    for c in np.unique(y_all):
        c_idx = idx_all[y_all == c]
        if len(c_idx) > MAX_CELLS_PER_CLASS:
            c_idx = rng.choice(c_idx, size=MAX_CELLS_PER_CLASS, replace=False)
        sub_idx.append(c_idx)
    sub_idx = np.sort(np.concatenate(sub_idx))
    print(f"Subsampled to {len(sub_idx)} cells for silhouette computation.", flush=True)

    y_sub = y_all[sub_idx]

    # (A) original stored embedding -- however the object was actually processed for clustering
    X_pca_full = adata.obsm["X_pca"][sub_idx]
    print(f"Original stored X_pca shape used: {X_pca_full.shape}", flush=True)

    # (B) fresh PCA restricted to panel genes only, same normalization as the restriction experiment.
    # Fit generously (n_comps=100, the practical ceiling given 366 features) ONCE, then evaluate
    # silhouette at several truncations -- rather than arbitrarily matching the original embedding's
    # 20 dimensions, which was chosen for a very different (batch-corrected, 33.6k-gene) dataset and
    # has no reason to also be the right number of components for a from-scratch 366-gene PCA. Capping
    # at 20 could truncate real panel-recoverable structure and make the panel look worse than it is.
    gene_idx_common = adata.var_names.isin(common_genes)
    print(f"Panel genes used: {gene_idx_common.sum()}", flush=True)
    counts_raw = sp.csr_matrix(adata.layers["counts"])
    X_panel_norm = normalize_log1p(counts_raw[sub_idx][:, gene_idx_common])
    X_panel_scaled = StandardScaler(with_mean=False).fit_transform(X_panel_norm)
    n_comps_max = min(100, X_panel_scaled.shape[1] - 1)
    X_pca_panel_full = PCA(n_components=n_comps_max, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_panel_scaled.todense())
    )
    print(f"Panel-gene PCA fit with {n_comps_max} components; sweeping truncations for sensitivity.", flush=True)

    sweep_ks = [10, 20, 30, 50, 75, n_comps_max]
    sweep_rows = []
    for k in sweep_ks:
        s = silhouette_score(X_pca_panel_full[:, :k], y_sub)
        sweep_rows.append({"n_comps": k, "sil_panel_overall": s})
        print(f"  panel silhouette at n_comps={k}: {s:.3f}", flush=True)
    sweep_df = pd.DataFrame(sweep_rows)
    sweep_df.to_csv(f"{OUT_DIR}/silhouette_ncomps_sensitivity.csv", index=False)

    # headline panel value: best across the sweep (most generous/defensible choice for the panel side)
    best_row = sweep_df.loc[sweep_df["sil_panel_overall"].idxmax()]
    best_k = int(best_row["n_comps"])
    X_pca_panel = X_pca_panel_full[:, :best_k]
    print(f"Using n_comps={best_k} (best in sweep) as the headline panel embedding.", flush=True)

    sil_full_overall = silhouette_score(X_pca_full, y_sub)
    sil_panel_overall = silhouette_score(X_pca_panel, y_sub)
    print(f"Overall silhouette -- original embedding (all genes, {X_pca_full.shape[1]} comps): {sil_full_overall:.3f}", flush=True)
    print(f"Overall silhouette -- panel-gene PCA ({best_k} comps):                             {sil_panel_overall:.3f}", flush=True)

    sil_full_per_cell = silhouette_samples(X_pca_full, y_sub)
    sil_panel_per_cell = silhouette_samples(X_pca_panel, y_sub)

    result = pd.DataFrame({"subtype": y_sub, "sil_full": sil_full_per_cell, "sil_panel": sil_panel_per_cell})
    per_class = result.groupby("subtype").mean()
    per_class["delta_sil"] = per_class["sil_full"] - per_class["sil_panel"]
    per_class["n_cells_subsampled"] = result.groupby("subtype").size()
    per_class = per_class.sort_values("sil_full", ascending=True)
    per_class.to_csv(f"{OUT_DIR}/per_subtype_silhouette.csv")
    print(per_class, flush=True)
    print("DONE.", flush=True)


if __name__ == "__main__":
    main()
