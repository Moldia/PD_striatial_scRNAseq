"""
Follow-up to 6b/6c: apply the SAME integration approach used in the original manuscript
(Harmony batch correction, confirmed in their Methods: "we applied Harmony for data
integration and correction" / "we used the Harmony algorithm on each cell population")
to the panel-gene-restricted PCA, so the full-vs-panel silhouette/UMAP comparison is no
longer confounded by one side being batch-corrected and the other not.

Batch key: donor (`Subject`) -- the manuscript describes correcting for "differences in
sample processing" / "sequencing batches", but does not give the exact obs column used.
Subject-level correction is the most defensible proxy available in this object and is the
most directly relevant to our question (does the panel resolve subtypes across donors).

UPDATE: rather than fixing n_comps=15 (matching the manuscript's methods for the ORIGINAL,
33.6k-gene, already-integrated embedding), this version sweeps several PC counts for the
panel-only PCA and refits Harmony separately at each -- the concern being that 15 PCs may
be too few for a from-scratch 366-gene embedding to preserve real astrocyte-subtype signal
distinct from what Harmony ends up removing as "batch". Unlike a plain-PCA sensitivity sweep
(where truncating post-hoc is valid), Harmony's correction depends on the joint structure of
all components fed to it, so each k needs its own full Harmony refit, not a post-hoc slice.

Reports both overall (26-class) and astrocyte-subset (A0/AR1/AR2/ARPs/SVZCs/WMAs) silhouette
per k, since the astrocyte group is specifically the one that looked structurally sensitive to
this choice, then uses whichever k maximizes ASTROCYTE silhouette for the final UMAP/report.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import harmonypy
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_samples, silhouette_score
from sklearn.preprocessing import StandardScaler

GLIA_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

LABEL_COL = "subpopulations"
GLIAL_POPULATIONS = ["Oligodendrocytes", "Astrocytes", "OPCs", "Microglia", "EpCs"]
ASTRO_SUBTYPES = ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"]
BATCH_KEY = "Subject"
N_COMPS_MAX = 100
N_COMPS_SWEEP = [10, 15, 20, 30, 50, 75, 100]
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

    # --- panel-gene PCA, fit generously once ---
    counts_raw = sp.csr_matrix(adata.layers["counts"])
    X_panel_norm = normalize_log1p(counts_raw[:, gene_idx_common])
    X_panel_scaled = StandardScaler(with_mean=False).fit_transform(X_panel_norm)
    X_pca_panel_full = PCA(n_components=N_COMPS_MAX, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_panel_scaled.todense())
    )
    log(f"Panel PCA (pre-Harmony) fit with {N_COMPS_MAX} components.")

    # --- subsample for silhouette (shared across the sweep) ---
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

    X_pca_full_sub = adata.obsm["X_pca"][sub_idx]
    sil_full_overall = silhouette_score(X_pca_full_sub, y_sub)
    sil_full_astro = silhouette_score(X_pca_full_sub[astro_mask_sub], y_sub[astro_mask_sub])
    log(f"Reference (original embedding) -- overall silhouette: {sil_full_overall:.3f}, astro-only: {sil_full_astro:.3f}")

    # --- sweep: refit Harmony separately at each candidate n_comps ---
    meta = adata.obs[[BATCH_KEY]].copy()
    sweep_rows = []
    harmony_embeddings = {}
    for k in N_COMPS_SWEEP:
        log(f"--- Harmony at n_comps={k} ---")
        X_k = X_pca_panel_full[:, :k]
        Z_corr = run_harmony(X_k, meta)
        harmony_embeddings[k] = Z_corr
        Z_sub = Z_corr[sub_idx]
        sil_overall = silhouette_score(Z_sub, y_sub)
        sil_astro = silhouette_score(Z_sub[astro_mask_sub], y_sub[astro_mask_sub])
        sweep_rows.append({"n_comps": k, "sil_panel_harmony_overall": sil_overall, "sil_panel_harmony_astro": sil_astro})
        log(f"  n_comps={k}: overall silhouette={sil_overall:.3f}, astro-only silhouette={sil_astro:.3f}")

    sweep_df = pd.DataFrame(sweep_rows)
    sweep_df["sil_full_overall_ref"] = sil_full_overall
    sweep_df["sil_full_astro_ref"] = sil_full_astro
    sweep_df.to_csv(f"{OUT_DIR}/harmony_ncomps_sensitivity.csv", index=False)
    log(str(sweep_df))

    # headline: whichever k maximizes ASTROCYTE silhouette (the user's specific concern)
    best_k = int(sweep_df.loc[sweep_df["sil_panel_harmony_astro"].idxmax(), "n_comps"])
    log(f"Best n_comps for astrocyte silhouette: {best_k} -- used for final per-class table and UMAP.")
    X_pca_panel_harmony = harmony_embeddings[best_k]
    np.save(f"{OUT_DIR}/panel_pca_harmony.npy", X_pca_panel_harmony)
    with open(f"{OUT_DIR}/harmony_best_ncomps.txt", "w") as f:
        f.write(str(best_k))

    # --- per-class silhouette table at best_k ---
    Z_sub_best = X_pca_panel_harmony[sub_idx]
    sil_full_per_cell = silhouette_samples(X_pca_full_sub, y_sub)
    sil_panel_harmony_per_cell = silhouette_samples(Z_sub_best, y_sub)
    result = pd.DataFrame({
        "subtype": y_sub, "sil_full": sil_full_per_cell, "sil_panel_harmony": sil_panel_harmony_per_cell,
    })
    per_class = result.groupby("subtype").mean()
    per_class["delta_sil"] = per_class["sil_full"] - per_class["sil_panel_harmony"]
    per_class["n_cells_subsampled"] = result.groupby("subtype").size()
    per_class = per_class.sort_values("sil_full", ascending=True)
    per_class.to_csv(f"{OUT_DIR}/per_subtype_silhouette_harmony.csv")
    log(str(per_class))

    # --- UMAP at best_k, all cells ---
    log("Computing UMAP from Harmony-corrected panel embedding (best n_comps, all cells)...")
    a_panel = sc.AnnData(np.zeros((adata.n_obs, 1)), obs=adata.obs[[LABEL_COL, BATCH_KEY]].copy())
    a_panel.obsm["X_pca_harmony"] = X_pca_panel_harmony
    sc.pp.neighbors(a_panel, use_rep="X_pca_harmony", random_state=RANDOM_STATE)
    sc.tl.umap(a_panel, random_state=RANDOM_STATE)
    umap_panel_harmony = a_panel.obsm["X_umap"]

    log("Computing UMAP from original stored X_pca (all cells)...")
    a_full = sc.AnnData(np.zeros((adata.n_obs, 1)), obs=adata.obs[[LABEL_COL]].copy())
    a_full.obsm["X_pca"] = adata.obsm["X_pca"]
    sc.pp.neighbors(a_full, use_rep="X_pca", random_state=RANDOM_STATE)
    sc.tl.umap(a_full, random_state=RANDOM_STATE)
    umap_full = a_full.obsm["X_umap"]

    umap_result = pd.DataFrame({
        "subtype": y_all,
        "umap_full_1": umap_full[:, 0], "umap_full_2": umap_full[:, 1],
        "umap_panel_harmony_1": umap_panel_harmony[:, 0], "umap_panel_harmony_2": umap_panel_harmony[:, 1],
    })
    umap_result.to_csv(f"{OUT_DIR}/umap_full_vs_panel_harmony.csv", index=False)
    log("Saved umap_full_vs_panel_harmony.csv")
    log("DONE.")


if __name__ == "__main__":
    main()
