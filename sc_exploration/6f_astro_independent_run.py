"""
New analysis (separate from the restriction experiment / Harmony fairness checks): are
astrocyte subtypes well-separated when EACH dataset is embedded independently, on its own
terms, with its own cells and its own labels -- no cross-training, no classifier.

(A) snRNA-seq astrocytes (population == 'Astrocytes'), restricted to the 366 Xenium panel
    genes (the genes actually available on the real platform), own PCA + silhouette.
(B) Real Xenium astrocytes (level_2 == 'Astrocytes'), its own 366 genes (that's all it has),
    own PCA + silhouette, using Xenium's own subtype calls (level_3) as labels.

This grounds the panel-restriction question in REAL Xenium technical noise (segmentation,
spillover, sensitivity) rather than only the snRNA-seq-quality simulation used elsewhere --
if real Xenium data independently shows the same astrocyte-subtype separability (or lack of
it) as the panel-restricted snRNA-seq proxy, that's real-world corroboration, not just theory.

Swept n_comps in {20, 30, 40} per user request, on both datasets independently.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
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


def pca_silhouette_sweep(X_scaled, y, label, rng, n_comps_max=40):
    sub_idx = stratified_subsample(y, MAX_CELLS_PER_CLASS, rng)
    X_full_pca = PCA(n_components=n_comps_max, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_scaled.todense()) if sp.issparse(X_scaled) else X_scaled
    )
    rows = []
    for k in N_COMPS_LIST:
        Xk_sub = X_full_pca[sub_idx, :k]
        y_sub = y[sub_idx]
        sil_overall = silhouette_score(Xk_sub, y_sub)
        rows.append({"dataset": label, "n_comps": k, "sil_overall": sil_overall})
        log(f"  [{label}] n_comps={k}: silhouette={sil_overall:.3f}")
    # per-class at the middle value (30) for the detailed table
    k_mid = 30 if 30 in N_COMPS_LIST else N_COMPS_LIST[len(N_COMPS_LIST) // 2]
    Xmid_sub = X_full_pca[sub_idx, :k_mid]
    y_sub = y[sub_idx]
    sil_per_cell = silhouette_samples(Xmid_sub, y_sub)
    per_class = pd.DataFrame({"subtype": y_sub, "silhouette": sil_per_cell}).groupby("subtype").mean()
    per_class["n_cells_subsampled"] = pd.Series(y_sub).value_counts()
    per_class["dataset"] = label
    per_class["n_comps"] = k_mid
    return pd.DataFrame(rows), per_class, X_full_pca, sub_idx


def main():
    rng = np.random.default_rng(RANDOM_STATE)
    common_genes = pd.read_csv(f"{OUT_DIR}/common_genes.csv")["gene"].tolist()

    # --- (A) snRNA-seq astrocytes, panel genes only ---
    log("Loading snRNA-seq glia reference...")
    sc_adata = sc.read(SC_PATH)
    sc_adata.var_names_make_unique()
    sc_astro = sc_adata[sc_adata.obs["population"] == "Astrocytes"].copy()
    sc_astro.obs["subpopulations"] = sc_astro.obs["subpopulations"].astype(str)
    log(f"snRNA-seq astrocytes: {sc_astro.n_obs} cells, subtypes: {sc_astro.obs['subpopulations'].value_counts().to_dict()}")

    gene_idx_sc = sc_astro.var_names.isin(common_genes)
    panel_gene_order = list(sc_astro.var_names[gene_idx_sc])
    log(f"Panel genes present in snRNA reference: {len(panel_gene_order)}")
    counts_sc = sp.csr_matrix(sc_astro.layers["counts"])[:, gene_idx_sc]
    X_sc_norm = normalize_log1p(counts_sc)
    X_sc_scaled = StandardScaler(with_mean=False).fit_transform(X_sc_norm)
    y_sc = sc_astro.obs["subpopulations"].to_numpy()

    sweep_sc, per_class_sc, pca_full_sc, sub_idx_sc = pca_silhouette_sweep(
        X_sc_scaled, y_sc, "snRNA-seq (panel genes)", rng
    )

    # --- (B) real Xenium astrocytes, its own 366 genes, its own labels ---
    log("Loading Xenium spatial data...")
    xen_adata = sc.read(XEN_PATH)
    xen_adata.var_names_make_unique()
    xen_astro = xen_adata[xen_adata.obs["level_2"] == "Astrocytes"].copy()
    xen_astro.obs["level_3"] = xen_astro.obs["level_3"].astype(str)
    log(f"Xenium astrocytes: {xen_astro.n_obs} cells, subtypes: {xen_astro.obs['level_3'].value_counts().to_dict()}")

    # align to the same gene order as the snRNA-seq side for a like-for-like PCA basis
    xen_astro = xen_astro[:, panel_gene_order].copy()
    counts_xen = sp.csr_matrix(xen_astro.layers["raw"])
    X_xen_norm = normalize_log1p(counts_xen)
    X_xen_scaled = StandardScaler(with_mean=False).fit_transform(X_xen_norm)
    y_xen = xen_astro.obs["level_3"].to_numpy()

    sweep_xen, per_class_xen, pca_full_xen, sub_idx_xen = pca_silhouette_sweep(
        X_xen_scaled, y_xen, "Xenium (real data)", rng
    )

    # --- save sweep + per-class results ---
    sweep_all = pd.concat([sweep_sc, sweep_xen], ignore_index=True)
    sweep_all.to_csv(f"{OUT_DIR}/astro_independent_ncomps_sweep.csv", index=False)
    log(str(sweep_all))

    per_class_all = pd.concat([per_class_sc, per_class_xen])
    per_class_all.to_csv(f"{OUT_DIR}/astro_independent_per_subtype_silhouette.csv")
    log(str(per_class_all))

    # --- UMAP at n_comps=30 for visual confirmation, both datasets ---
    log("Computing UMAP (n_comps=30) for both datasets...")
    k_umap = 30
    a_sc = sc.AnnData(np.zeros((sc_astro.n_obs, 1)), obs=sc_astro.obs[["subpopulations"]].copy())
    a_sc.obsm["X_pca"] = pca_full_sc[:, :k_umap]
    sc.pp.neighbors(a_sc, use_rep="X_pca", random_state=RANDOM_STATE)
    sc.tl.umap(a_sc, random_state=RANDOM_STATE)

    a_xen = sc.AnnData(np.zeros((xen_astro.n_obs, 1)), obs=xen_astro.obs[["level_3"]].copy())
    a_xen.obsm["X_pca"] = pca_full_xen[:, :k_umap]
    sc.pp.neighbors(a_xen, use_rep="X_pca", random_state=RANDOM_STATE)
    sc.tl.umap(a_xen, random_state=RANDOM_STATE)

    umap_sc_df = pd.DataFrame({
        "subtype": y_sc, "umap_1": a_sc.obsm["X_umap"][:, 0], "umap_2": a_sc.obsm["X_umap"][:, 1],
    })
    umap_xen_df = pd.DataFrame({
        "subtype": y_xen, "umap_1": a_xen.obsm["X_umap"][:, 0], "umap_2": a_xen.obsm["X_umap"][:, 1],
    })
    umap_sc_df.to_csv(f"{OUT_DIR}/astro_independent_umap_snRNA.csv", index=False)
    umap_xen_df.to_csv(f"{OUT_DIR}/astro_independent_umap_xenium.csv", index=False)
    log("Saved UMAP coordinates for both datasets.")
    log("DONE.")


if __name__ == "__main__":
    main()
