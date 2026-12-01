"""
Extends 6f_astro_independent_run.py: adds a Harmony-corrected version of the SAME
astrocyte-only, per-dataset-independent analysis, so we can directly test whether Harmony
correction helps or over-corrects (removes real biological signal) when applied to just
the astrocyte subset -- a cleaner test than Part 4c since it doesn't involve the
classifier/full-26-subtype entanglement, and each dataset's own natural batch key is used
(snRNA-seq: Subject, 56 donors; Xenium: sample, 20 donors).

Produces, for both datasets, both WITH and WITHOUT Harmony, at n_comps in {20,30,40}:
overall silhouette, per-subtype silhouette (at n_comps=30), and UMAP coordinates -- so the
notebook can show all 4 combinations side by side.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import harmonypy
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import silhouette_samples, silhouette_score

SC_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
XEN_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

N_COMPS_LIST = [20, 30, 40]
MAX_CELLS_PER_CLASS = 2000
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


def stratified_subsample(y, max_per_class, rng):
    idx_all = np.arange(len(y))
    sub_idx = []
    for c in np.unique(y):
        c_idx = idx_all[y == c]
        if len(c_idx) > max_per_class:
            c_idx = rng.choice(c_idx, size=max_per_class, replace=False)
        sub_idx.append(c_idx)
    return np.sort(np.concatenate(sub_idx))


def run_harmony(X_pca, meta, batch_key):
    ho = harmonypy.run_harmony(X_pca, meta, [batch_key], random_state=RANDOM_STATE)
    Z_corr = ho.Z_corr
    if hasattr(Z_corr, "cpu"):
        Z_corr = Z_corr.cpu().numpy()
    Z_corr = np.asarray(Z_corr)
    if Z_corr.shape[0] != X_pca.shape[0]:
        Z_corr = Z_corr.T
    assert Z_corr.shape == X_pca.shape
    return Z_corr


def main():
    rng = np.random.default_rng(RANDOM_STATE)
    common_genes = pd.read_csv(f"{OUT_DIR}/common_genes.csv")["gene"].tolist()
    n_comps_max = max(N_COMPS_LIST)

    # ================= snRNA-seq astrocytes =================
    log("Loading snRNA-seq glia reference...")
    sc_adata = sc.read(SC_PATH)
    sc_adata.var_names_make_unique()
    sc_astro = sc_adata[sc_adata.obs["population"] == "Astrocytes"].copy()
    sc_astro.obs["subpopulations"] = sc_astro.obs["subpopulations"].astype(str)
    log(f"snRNA-seq astrocytes: {sc_astro.n_obs} cells, donors: {sc_astro.obs['Subject'].nunique()}")

    gene_idx_sc = sc_astro.var_names.isin(common_genes)
    panel_gene_order = list(sc_astro.var_names[gene_idx_sc])
    counts_sc = sp.csr_matrix(sc_astro.layers["counts"])[:, gene_idx_sc]
    X_sc_norm = normalize_log1p(counts_sc)
    X_sc_scaled = StandardScaler(with_mean=False).fit_transform(X_sc_norm)
    y_sc = sc_astro.obs["subpopulations"].to_numpy()
    meta_sc = sc_astro.obs[["Subject"]].copy()

    pca_sc_full = PCA(n_components=n_comps_max, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_sc_scaled.todense())
    )
    sub_idx_sc = stratified_subsample(y_sc, MAX_CELLS_PER_CLASS, rng)

    sweep_rows = []
    harmony_pca_sc = {}
    for k in N_COMPS_LIST:
        log(f"[snRNA-seq] Harmony at n_comps={k}...")
        Zc = run_harmony(pca_sc_full[:, :k], meta_sc, "Subject")
        harmony_pca_sc[k] = Zc
        sil_no_h = silhouette_score(pca_sc_full[sub_idx_sc, :k], y_sc[sub_idx_sc])
        sil_h = silhouette_score(Zc[sub_idx_sc], y_sc[sub_idx_sc])
        log(f"  n_comps={k}: no-Harmony={sil_no_h:.3f}, Harmony={sil_h:.3f}")
        sweep_rows.append({"dataset": "snRNA-seq (panel genes)", "n_comps": k, "correction": "No batch correction", "sil_overall": sil_no_h})
        sweep_rows.append({"dataset": "snRNA-seq (panel genes)", "n_comps": k, "correction": "Harmony", "sil_overall": sil_h})

    # ================= Xenium astrocytes =================
    log("Loading Xenium spatial data...")
    xen_adata = sc.read(XEN_PATH)
    xen_adata.var_names_make_unique()
    xen_astro = xen_adata[xen_adata.obs["level_2"] == "Astrocytes"].copy()
    xen_astro.obs["level_3"] = xen_astro.obs["level_3"].astype(str)
    log(f"Xenium astrocytes: {xen_astro.n_obs} cells, donors (sample): {xen_astro.obs['sample'].nunique()}")

    xen_astro = xen_astro[:, panel_gene_order].copy()
    counts_xen = sp.csr_matrix(xen_astro.layers["raw"])
    X_xen_norm = normalize_log1p(counts_xen)
    X_xen_scaled = StandardScaler(with_mean=False).fit_transform(X_xen_norm)
    y_xen = xen_astro.obs["level_3"].to_numpy()
    meta_xen = xen_astro.obs[["sample"]].copy()
    meta_xen["sample"] = meta_xen["sample"].astype(str)

    pca_xen_full = PCA(n_components=n_comps_max, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_xen_scaled.todense())
    )
    sub_idx_xen = stratified_subsample(y_xen, MAX_CELLS_PER_CLASS, rng)

    harmony_pca_xen = {}
    for k in N_COMPS_LIST:
        log(f"[Xenium] Harmony at n_comps={k}...")
        Zc = run_harmony(pca_xen_full[:, :k], meta_xen, "sample")
        harmony_pca_xen[k] = Zc
        sil_no_h = silhouette_score(pca_xen_full[sub_idx_xen, :k], y_xen[sub_idx_xen])
        sil_h = silhouette_score(Zc[sub_idx_xen], y_xen[sub_idx_xen])
        log(f"  n_comps={k}: no-Harmony={sil_no_h:.3f}, Harmony={sil_h:.3f}")
        sweep_rows.append({"dataset": "Xenium (real data)", "n_comps": k, "correction": "No batch correction", "sil_overall": sil_no_h})
        sweep_rows.append({"dataset": "Xenium (real data)", "n_comps": k, "correction": "Harmony", "sil_overall": sil_h})

    sweep_df = pd.DataFrame(sweep_rows)
    sweep_df.to_csv(f"{OUT_DIR}/astro_independent_harmony_ncomps_sweep.csv", index=False)
    log(str(sweep_df))

    # ================= per-subtype at n_comps=30, both datasets, both conditions =================
    k_mid = 30
    per_class_rows = []
    for label, pca_no_h, pca_h, y, sub_idx in [
        ("snRNA-seq (panel genes)", pca_sc_full, harmony_pca_sc[k_mid], y_sc, sub_idx_sc),
        ("Xenium (real data)", pca_xen_full, harmony_pca_xen[k_mid], y_xen, sub_idx_xen),
    ]:
        y_sub = y[sub_idx]
        sil_no_h = silhouette_samples(pca_no_h[sub_idx, :k_mid], y_sub)
        sil_h = silhouette_samples(pca_h[sub_idx], y_sub)
        df = pd.DataFrame({"subtype": y_sub, "sil_no_harmony": sil_no_h, "sil_harmony": sil_h})
        per_class = df.groupby("subtype").mean()
        per_class["dataset"] = label
        per_class_rows.append(per_class)
    per_class_all = pd.concat(per_class_rows)
    per_class_all.to_csv(f"{OUT_DIR}/astro_independent_harmony_per_subtype.csv")
    log(str(per_class_all))

    # ================= UMAP, both datasets, both conditions, n_comps=30 =================
    log("Computing UMAPs (n_comps=30) for all 4 combinations...")

    def compute_umap(X, obs_df, label_col):
        a = sc.AnnData(np.zeros((X.shape[0], 1)), obs=obs_df.copy())
        a.obsm["X_pca"] = X
        sc.pp.neighbors(a, use_rep="X_pca", random_state=RANDOM_STATE)
        sc.tl.umap(a, random_state=RANDOM_STATE)
        return a.obsm["X_umap"]

    umap_sc_no_h = compute_umap(pca_sc_full[:, :k_mid], sc_astro.obs[["subpopulations"]], "subpopulations")
    umap_sc_h = compute_umap(harmony_pca_sc[k_mid], sc_astro.obs[["subpopulations"]], "subpopulations")
    umap_xen_no_h = compute_umap(pca_xen_full[:, :k_mid], xen_astro.obs[["level_3"]], "level_3")
    umap_xen_h = compute_umap(harmony_pca_xen[k_mid], xen_astro.obs[["level_3"]], "level_3")

    pd.DataFrame({
        "subtype": y_sc,
        "umap_no_harmony_1": umap_sc_no_h[:, 0], "umap_no_harmony_2": umap_sc_no_h[:, 1],
        "umap_harmony_1": umap_sc_h[:, 0], "umap_harmony_2": umap_sc_h[:, 1],
    }).to_csv(f"{OUT_DIR}/astro_independent_harmony_umap_snRNA.csv", index=False)

    pd.DataFrame({
        "subtype": y_xen,
        "umap_no_harmony_1": umap_xen_no_h[:, 0], "umap_no_harmony_2": umap_xen_no_h[:, 1],
        "umap_harmony_1": umap_xen_h[:, 0], "umap_harmony_2": umap_xen_h[:, 1],
    }).to_csv(f"{OUT_DIR}/astro_independent_harmony_umap_xenium.csv", index=False)

    log("Saved all UMAP coordinates.")
    log("DONE.")


if __name__ == "__main__":
    main()
