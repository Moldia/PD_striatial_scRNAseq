"""
Follow-up to 6_xenium_panel_sufficiency_run.py / 6b_xenium_panel_silhouette_run.py: visual
confirmation of separability. Computes UMAP from (A) the ORIGINAL stored PCA embedding
(all genes, however the object was originally processed) and (B) a freshly computed PCA
restricted to the 366 Xenium panel genes, both on all 257,345 glial cells (no subsampling --
UMAP scales fine unlike the O(n^2) silhouette computation). Saves coordinates + labels for
plotting in the notebook.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

GLIA_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

LABEL_COL = "subpopulations"
GLIAL_POPULATIONS = ["Oligodendrocytes", "Astrocytes", "OPCs", "Microglia", "EpCs"]
RANDOM_STATE = 0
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
    print(f"Glial cells: {adata.n_obs}", flush=True)

    gene_idx_common = adata.var_names.isin(common_genes)
    print(f"Panel genes used: {gene_idx_common.sum()}", flush=True)

    # (A) UMAP from the original stored embedding
    print("Computing UMAP from original stored X_pca...", flush=True)
    a_full = sc.AnnData(np.zeros((adata.n_obs, 1)), obs=adata.obs[[LABEL_COL]].copy())
    a_full.obsm["X_pca"] = adata.obsm["X_pca"]
    sc.pp.neighbors(a_full, use_rep="X_pca", random_state=RANDOM_STATE)
    sc.tl.umap(a_full, random_state=RANDOM_STATE)
    umap_full = a_full.obsm["X_umap"]

    # (B) UMAP from a fresh PCA restricted to panel genes only, same normalization as elsewhere
    print("Computing panel-gene PCA + UMAP...", flush=True)
    counts_raw = sp.csr_matrix(adata.layers["counts"])
    X_panel_norm = normalize_log1p(counts_raw[:, gene_idx_common])
    X_panel_scaled = StandardScaler(with_mean=False).fit_transform(X_panel_norm)
    # n_comps=50: a PCA variance-explained check (no Harmony/batch correction involved at all)
    # found NO sharp elbow for the 366-gene panel -- variance is smeared thinly across dozens of
    # components (26% cumulative by PC5, only 41% by PC50, 54% by PC100 -- smooth decay, no knee),
    # so a pure unsupervised "optimal PCs" criterion doesn't give a clean cutoff here. Falling back
    # to where the label-informed overall silhouette (6b sweep) actually plateaus -- 50 -- as the
    # most relevant available criterion. n_comps=100 (tried previously) technically has marginally
    # higher silhouette but visibly fragments the UMAP into noise-driven spurious branches, since
    # UMAP's k-NN graph is far more sensitive to added noise dimensions than silhouette is.
    n_comps = 25
    print(f"Using n_comps={n_comps} for panel PCA (user-requested, testing whether fewer comps gives a cleaner UMAP)", flush=True)
    X_pca_panel = PCA(n_components=n_comps, random_state=RANDOM_STATE).fit_transform(
        np.asarray(X_panel_scaled.todense())
    )
    a_panel = sc.AnnData(np.zeros((adata.n_obs, 1)), obs=adata.obs[[LABEL_COL]].copy())
    a_panel.obsm["X_pca"] = X_pca_panel
    sc.pp.neighbors(a_panel, use_rep="X_pca", random_state=RANDOM_STATE)
    sc.tl.umap(a_panel, random_state=RANDOM_STATE)
    umap_panel = a_panel.obsm["X_umap"]

    result = pd.DataFrame({
        "subtype": adata.obs[LABEL_COL].to_numpy(),
        "umap_full_1": umap_full[:, 0], "umap_full_2": umap_full[:, 1],
        "umap_panel_1": umap_panel[:, 0], "umap_panel_2": umap_panel[:, 1],
    })
    result.to_csv(f"{OUT_DIR}/umap_full_vs_panel.csv", index=False)
    print("Saved umap_full_vs_panel.csv", flush=True)
    print("DONE.", flush=True)


if __name__ == "__main__":
    main()
