"""
Follow-up to 6d: the n_comps sweep there (10-100) showed astrocyte-subset silhouette
improving monotonically but with clearly diminishing returns (10->50: big gains,
50->100: +0.003 only). This extends the sweep to test whether going further -- up to
using essentially ALL possible PCA components for the 366-gene panel (365, the practical
ceiling given 366 features) -- keeps helping, plateaus, or reverses (Harmony's k-means-based
correction can degrade in very high-dimensional, noise-dominated spaces).

Appends results to harmony_ncomps_sensitivity.csv from 6d so the full curve (10 to 365)
lives in one place.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import harmonypy
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

GLIA_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

LABEL_COL = "subpopulations"
GLIAL_POPULATIONS = ["Oligodendrocytes", "Astrocytes", "OPCs", "Microglia", "EpCs"]
ASTRO_SUBTYPES = ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"]
BATCH_KEY = "Subject"
N_COMPS_MAX = 365  # practical ceiling: 366 panel genes - 1
EXTRA_SWEEP = [150, 200, 300, 365]
MAX_CELLS_PER_CLASS = 500
RANDOM_STATE = 0
TARGET_SUM = 1e4


def log(msg):
    print(msg, flush=True)


def normalize_log1p(mat, target_sum=TARGET_SUM):
    mat = sp.csr_matrix(mat, dtype=np.float32)
    counts_per_cell = np.asarray(mat.sum(axis=1)).ravel()
    counts_per_cell[counts_per_cell == 0] = 1.0
    scale = target_sum / counts_per_cell
    mat = mat.multiply(scale[:, None]).tocsr()
    mat.data = np.log1p(mat.data)
    return mat


def run_harmony(X_pca, meta):
    ho = harmonypy.run_harmony(X_pca, meta, [BATCH_KEY], random_state=RANDOM_STATE)
    Z_corr = ho.Z_corr
    if hasattr(Z_corr, "cpu"):
        Z_corr = Z_corr.cpu().numpy()
    Z_corr = np.asarray(Z_corr)
    if Z_corr.shape[0] != X_pca.shape[0]:
        Z_corr = Z_corr.T
    assert Z_corr.shape == X_pca.shape, f"unexpected Harmony output shape: {Z_corr.shape} vs input {X_pca.shape}"
    return Z_corr


def main():
    log("Loading snRNA-seq glia reference...")
    adata = sc.read(GLIA_PATH)
    adata.var_names_make_unique()

    common_genes = pd.read_csv(f"{OUT_DIR}/common_genes.csv")["gene"].tolist()
    adata = adata[adata.obs["population"].isin(GLIAL_POPULATIONS)].copy()
    adata.obs[LABEL_COL] = adata.obs[LABEL_COL].astype(str)
    log(f"Glial cells: {adata.n_obs}, donors ({BATCH_KEY}): {adata.obs[BATCH_KEY].nunique()}")

    gene_idx_common = adata.var_names.isin(common_genes)
    log(f"Panel genes used: {gene_idx_common.sum()}")

    counts_raw = sp.csr_matrix(adata.layers["counts"])
    X_panel_norm = normalize_log1p(counts_raw[:, gene_idx_common])
    X_panel_scaled = StandardScaler(with_mean=False).fit_transform(X_panel_norm)
    n_comps_max = min(N_COMPS_MAX, X_panel_scaled.shape[1] - 1)
    X_pca_panel_full = PCA(n_components=n_comps_max, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_panel_scaled.todense())
    )
    log(f"Panel PCA (pre-Harmony) fit with {n_comps_max} components (near-full rank of the 366-gene panel).")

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
    y_sub = y_all[sub_idx]
    astro_mask_sub = np.isin(y_sub, ASTRO_SUBTYPES)

    meta = adata.obs[[BATCH_KEY]].copy()
    sweep_rows = []
    for k in [k for k in EXTRA_SWEEP if k <= n_comps_max]:
        log(f"--- Harmony at n_comps={k} ---")
        X_k = X_pca_panel_full[:, :k]
        Z_corr = run_harmony(X_k, meta)
        Z_sub = Z_corr[sub_idx]
        sil_overall = silhouette_score(Z_sub, y_sub)
        sil_astro = silhouette_score(Z_sub[astro_mask_sub], y_sub[astro_mask_sub])
        sweep_rows.append({"n_comps": k, "sil_panel_harmony_overall": sil_overall, "sil_panel_harmony_astro": sil_astro})
        log(f"  n_comps={k}: overall silhouette={sil_overall:.3f}, astro-only silhouette={sil_astro:.3f}")

    new_sweep_df = pd.DataFrame(sweep_rows)
    existing = pd.read_csv(f"{OUT_DIR}/harmony_ncomps_sensitivity.csv")
    ref_overall = existing["sil_full_overall_ref"].iloc[0]
    ref_astro = existing["sil_full_astro_ref"].iloc[0]
    new_sweep_df["sil_full_overall_ref"] = ref_overall
    new_sweep_df["sil_full_astro_ref"] = ref_astro
    combined = pd.concat([existing, new_sweep_df], ignore_index=True).sort_values("n_comps").reset_index(drop=True)
    combined.to_csv(f"{OUT_DIR}/harmony_ncomps_sensitivity.csv", index=False)
    log(str(combined))
    log("DONE.")


if __name__ == "__main__":
    main()
