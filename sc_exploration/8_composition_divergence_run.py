"""
Part 8: how diverse is each cell type's subtype composition across samples/donors?

For every major cell type, in both datasets, two independent measures of cross-sample
diversity:

  (a) Label-based: build a sample x subtype proportion table (restricted to samples with
      enough cells of that type), then compute the mean pairwise Jensen-Shannon divergence
      (JSD, base-2, bounded in [0,1]) between samples' subtype-proportion vectors. Low JSD =
      every sample has roughly the same subtype mix (homogeneous); high JSD = subtype
      composition varies a lot from sample to sample (some samples dominated by subtypes
      absent/rare in others).

  (b) Label-free / embedding-based: subset to that cell type, PCA on panel/LR genes, and
      compute the silhouette score using SAMPLE IDENTITY (not subtype) as the grouping
      variable. High sample-silhouette = cells from the same sample cluster together in
      expression space more than expected (i.e. each sample has its own distinctive
      state/composition); near-zero/negative = samples are well mixed in expression space
      (homogeneous). This doesn't depend on subtype labels at all, so it's a genuinely
      independent check on (a).

Two datasets, using their own natural "cell type" hierarchy and donor key:
  - Xenium (adata_annotated_for_sample_representation.h5ad): level_2 = cell type (includes
    MSN, Excitatory, Interneuron -- not just glia), level_3 = subtype, sample = donor (20).
  - snRNA-seq, full atlas incl. neurons (adata_all_combined_filt_liana_final.h5ad, the
    ligand-receptor gene panel object -- this is the one snRNA-seq object that actually
    contains MSNs/Exc/Interneuron, unlike the glia-only reference used elsewhere in this
    notebook): Population = cell type, Subpopulation = subtype, Subject = donor (64).
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.spatial.distance import jensenshannon
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import silhouette_score
from itertools import combinations

XEN_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
SC_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_all_combined_filt_liana_final.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

MIN_CELLS_PER_SAMPLE = 20     # a (celltype, sample) cell needs >= this many cells to count
MIN_SAMPLES_PER_TYPE = 5      # need >= this many qualifying samples to compute divergence
MAX_CELLS_PER_SAMPLE_EMBED = 300   # cap per sample for the embedding/silhouette part
MAX_CELLS_TOTAL_EMBED = 15000      # overall cap per cell type for PCA/silhouette tractability
N_COMPS = 30
RANDOM_STATE = 0
TARGET_SUM = 1e4

EXCLUDE_CELLTYPES = {"low quality", "missegmented"}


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


def pairwise_jsd(prop_matrix):
    """prop_matrix: samples x subtypes proportions. Returns list of pairwise JSDs."""
    vals = []
    for i, j in combinations(range(prop_matrix.shape[0]), 2):
        d = jensenshannon(prop_matrix[i], prop_matrix[j], base=2)
        if np.isfinite(d):
            vals.append(d)
    return vals


def label_based_divergence(obs, celltype_col, subtype_col, sample_col, dataset_label):
    rows = []
    jsd_rows = []
    for ct in sorted(obs[celltype_col].dropna().unique()):
        if str(ct).lower() in EXCLUDE_CELLTYPES:
            continue
        sub = obs[obs[celltype_col] == ct]
        counts = sub.groupby([sample_col, subtype_col]).size().unstack(fill_value=0)
        sample_totals = counts.sum(axis=1)
        qualifying = sample_totals[sample_totals >= MIN_CELLS_PER_SAMPLE].index
        counts = counts.loc[qualifying]
        if len(qualifying) < MIN_SAMPLES_PER_TYPE:
            log(f"  [{dataset_label}] {ct}: only {len(qualifying)} qualifying samples, skipping")
            continue
        props = counts.div(counts.sum(axis=1), axis=0).to_numpy()
        jsds = pairwise_jsd(props)
        for v in jsds:
            jsd_rows.append({"cell_type": ct, "dataset": dataset_label, "pairwise_jsd": v})
        rows.append({
            "cell_type": ct, "dataset": dataset_label,
            "n_qualifying_samples": len(qualifying),
            "n_subtypes": counts.shape[1],
            "mean_pairwise_jsd": float(np.mean(jsds)) if jsds else np.nan,
            "median_pairwise_jsd": float(np.median(jsds)) if jsds else np.nan,
        })
        log(f"  [{dataset_label}] {ct}: {len(qualifying)} samples, {counts.shape[1]} subtypes, "
            f"mean JSD={np.mean(jsds):.3f}" if jsds else f"  [{dataset_label}] {ct}: no valid JSDs")
    return pd.DataFrame(rows), pd.DataFrame(jsd_rows)


def embedding_based_divergence(X_norm, obs, celltype_col, sample_col, dataset_label, rng):
    rows = []
    for ct in sorted(obs[celltype_col].dropna().unique()):
        if str(ct).lower() in EXCLUDE_CELLTYPES:
            continue
        ct_mask = (obs[celltype_col] == ct).to_numpy()
        ct_idx = np.where(ct_mask)[0]
        sub_obs = obs.iloc[ct_idx]
        sample_counts = sub_obs[sample_col].value_counts()
        qualifying_samples = sample_counts[sample_counts >= MIN_CELLS_PER_SAMPLE].index
        if len(qualifying_samples) < MIN_SAMPLES_PER_TYPE:
            continue

        sel_idx = []
        for s in qualifying_samples:
            s_idx = ct_idx[(sub_obs[sample_col] == s).to_numpy()]
            if len(s_idx) > MAX_CELLS_PER_SAMPLE_EMBED:
                s_idx = rng.choice(s_idx, size=MAX_CELLS_PER_SAMPLE_EMBED, replace=False)
            sel_idx.append(s_idx)
        sel_idx = np.concatenate(sel_idx)
        if len(sel_idx) > MAX_CELLS_TOTAL_EMBED:
            sel_idx = rng.choice(sel_idx, size=MAX_CELLS_TOTAL_EMBED, replace=False)
        sel_idx = np.sort(sel_idx)

        n_comps = min(N_COMPS, len(sel_idx) - 1, X_norm.shape[1] - 1)
        if n_comps < 2:
            continue
        X_sub = np.asarray(X_norm[sel_idx].todense())
        X_scaled = StandardScaler(with_mean=False).fit_transform(X_sub)
        X_pca = PCA(n_components=n_comps, random_state=RANDOM_STATE).fit_transform(X_scaled)
        sample_labels = obs.iloc[sel_idx][sample_col].to_numpy()

        sil = silhouette_score(X_pca, sample_labels)
        rows.append({
            "cell_type": ct, "dataset": dataset_label,
            "n_cells_used": len(sel_idx), "n_samples_used": len(qualifying_samples),
            "n_comps": n_comps, "sample_silhouette": sil,
        })
        log(f"  [{dataset_label}] {ct}: n_cells={len(sel_idx)}, n_samples={len(qualifying_samples)}, "
            f"sample_silhouette={sil:.3f}")
    return pd.DataFrame(rows)


def main():
    rng = np.random.default_rng(RANDOM_STATE)

    log("=== Xenium ===")
    xen_adata = sc.read(XEN_PATH)
    xen_adata.obs["sample"] = xen_adata.obs["sample"].astype(str)
    xen_adata.obs["level_2"] = xen_adata.obs["level_2"].astype(str)
    xen_adata.obs["level_3"] = xen_adata.obs["level_3"].astype(str)
    log(f"Xenium: {xen_adata.n_obs} cells, {xen_adata.obs['level_2'].nunique()} cell types, "
        f"{xen_adata.obs['sample'].nunique()} samples")

    log("Label-based composition divergence (Xenium)...")
    xen_label_summary, xen_jsd_raw = label_based_divergence(
        xen_adata.obs, "level_2", "level_3", "sample", "Xenium"
    )

    log("Embedding-based (label-free) sample divergence (Xenium)...")
    X_xen_norm = normalize_log1p(xen_adata.layers["raw"])
    xen_embed_summary = embedding_based_divergence(
        X_xen_norm, xen_adata.obs, "level_2", "sample", "Xenium", rng
    )
    del xen_adata, X_xen_norm

    log("\n=== snRNA-seq (full atlas, incl. neurons) ===")
    sc_adata = sc.read(SC_PATH)
    sc_adata.obs["Subject"] = sc_adata.obs["Subject"].astype(str)
    sc_adata.obs["Population"] = sc_adata.obs["Population"].astype(str)
    sc_adata.obs["Subpopulation"] = sc_adata.obs["Subpopulation"].astype(str)
    log(f"snRNA-seq: {sc_adata.n_obs} cells, {sc_adata.obs['Population'].nunique()} cell types, "
        f"{sc_adata.obs['Subject'].nunique()} donors")

    log("Label-based composition divergence (snRNA-seq)...")
    sc_label_summary, sc_jsd_raw = label_based_divergence(
        sc_adata.obs, "Population", "Subpopulation", "Subject", "snRNA-seq"
    )

    log("Embedding-based (label-free) sample divergence (snRNA-seq)...")
    X_sc_norm = normalize_log1p(sc_adata.layers["raw"])
    sc_embed_summary = embedding_based_divergence(
        X_sc_norm, sc_adata.obs, "Population", "Subject", "snRNA-seq", rng
    )
    del sc_adata, X_sc_norm

    label_summary = pd.concat([xen_label_summary, sc_label_summary], ignore_index=True)
    jsd_raw = pd.concat([xen_jsd_raw, sc_jsd_raw], ignore_index=True)
    embed_summary = pd.concat([xen_embed_summary, sc_embed_summary], ignore_index=True)

    combined = label_summary.merge(embed_summary, on=["cell_type", "dataset"], how="outer")
    combined.to_csv(f"{OUT_DIR}/composition_divergence_summary.csv", index=False)
    jsd_raw.to_csv(f"{OUT_DIR}/composition_divergence_pairwise_jsd.csv", index=False)

    log("\n=== Combined summary ===")
    log(str(combined.sort_values(["dataset", "mean_pairwise_jsd"])))
    log("DONE.")


if __name__ == "__main__":
    main()
