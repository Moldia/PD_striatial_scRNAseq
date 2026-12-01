"""
Revised Part 8: composition divergence, restricted to true glial cell types only in BOTH
datasets (drops the MSN/neuron detour from the previous version -- that required switching the
snRNA-seq side to a different, ligand-receptor-gene-panel object; going back to the same
glia-only reference used throughout the rest of this notebook keeps preprocessing/gene-content
consistent with Parts 1-7). Xenium ("single cell", spatial) and snRNA-seq ("single nuc")
reported and plotted fully independently throughout -- never pooled/merged.

For each glial cell type, in each dataset: build per-subtype proportion-within-cell-type across
qualifying samples (>=20 cells of that cell type). For every subtype report:
  - mean proportion (how common the subtype typically is within its cell type)
  - SD of proportion across samples -- the per-subtype divergence measure: low SD = present at
    a similar level in every sample (homogeneous); high SD = concentrated in a subset of
    samples (patient-specific / heterogeneous).
Also keep the cell-type-level aggregates as before (mean pairwise JSD across samples' full
subtype-proportion vectors; label-free sample-identity silhouette on a per-cell-type PCA),
now restricted to the same 5 glial cell types in both datasets.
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

SC_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
XEN_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

MIN_CELLS_PER_SAMPLE = 20
MIN_SAMPLES_PER_TYPE = 5
MAX_CELLS_PER_SAMPLE_EMBED = 300
MAX_CELLS_TOTAL_EMBED = 15000
N_COMPS = 30
RANDOM_STATE = 0
TARGET_SUM = 1e4

GLIAL_CELLTYPES = ["Astrocytes", "EpCs", "Microglia", "OPCs", "Oligodendrocytes"]
EXCLUDE_SUBSTRINGS = ["misseg", "low expression", "low quality"]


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


def keep_label(label):
    low = str(label).lower()
    return not any(s in low for s in EXCLUDE_SUBSTRINGS)


def pairwise_jsd(prop_matrix):
    vals = []
    for i, j in combinations(range(prop_matrix.shape[0]), 2):
        d = jensenshannon(prop_matrix[i], prop_matrix[j], base=2)
        if np.isfinite(d):
            vals.append(d)
    return vals


def subtype_dispersion(obs, celltype_col, subtype_col, sample_col, dataset_label, celltypes):
    rows_subtype, rows_celltype, jsd_rows = [], [], []
    for ct in celltypes:
        sub = obs[obs[celltype_col] == ct].copy()
        sub = sub[sub[subtype_col].apply(keep_label)]
        counts = sub.groupby([sample_col, subtype_col]).size().unstack(fill_value=0)
        sample_totals = counts.sum(axis=1)
        qualifying = sample_totals[sample_totals >= MIN_CELLS_PER_SAMPLE].index
        counts = counts.loc[qualifying]
        if len(qualifying) < MIN_SAMPLES_PER_TYPE:
            log(f"  [{dataset_label}] {ct}: only {len(qualifying)} qualifying samples, skipping")
            continue
        props = counts.div(counts.sum(axis=1), axis=0)

        for subtype in props.columns:
            vals = props[subtype].to_numpy()
            rows_subtype.append({
                "cell_type": ct, "subtype": subtype, "dataset": dataset_label,
                "n_samples": len(qualifying),
                "mean_proportion": float(vals.mean()),
                "sd_proportion": float(vals.std()),
            })

        jsds = pairwise_jsd(props.to_numpy())
        for v in jsds:
            jsd_rows.append({"cell_type": ct, "dataset": dataset_label, "pairwise_jsd": v})
        rows_celltype.append({
            "cell_type": ct, "dataset": dataset_label,
            "n_qualifying_samples": len(qualifying), "n_subtypes": counts.shape[1],
            "mean_pairwise_jsd": float(np.mean(jsds)) if jsds else np.nan,
        })
        log(f"  [{dataset_label}] {ct}: {len(qualifying)} samples, {counts.shape[1]} subtypes, "
            f"mean JSD={np.mean(jsds):.3f}" if jsds else f"  [{dataset_label}] {ct}: no valid JSDs")
    return pd.DataFrame(rows_subtype), pd.DataFrame(rows_celltype), pd.DataFrame(jsd_rows)


def embedding_based_divergence(X_norm, obs, celltype_col, sample_col, dataset_label, rng, celltypes):
    rows = []
    for ct in celltypes:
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

    log('=== Xenium ("single cell", glial only) ===')
    xen_adata = sc.read(XEN_PATH)
    xen_adata = xen_adata[xen_adata.obs["level_1"] == "Glial"].copy()
    xen_adata.obs["sample"] = xen_adata.obs["sample"].astype(str)
    xen_adata.obs["level_2"] = xen_adata.obs["level_2"].astype(str)
    xen_adata.obs["level_3"] = xen_adata.obs["level_3"].astype(str)
    log(f"Xenium glial cells: {xen_adata.n_obs}, cell types present: {sorted(xen_adata.obs['level_2'].unique())}")

    xen_subtype, xen_celltype, xen_jsd = subtype_dispersion(
        xen_adata.obs, "level_2", "level_3", "sample", "Xenium (single cell)", GLIAL_CELLTYPES
    )
    X_xen_norm = normalize_log1p(xen_adata.layers["raw"])
    xen_embed = embedding_based_divergence(
        X_xen_norm, xen_adata.obs, "level_2", "sample", "Xenium (single cell)", rng, GLIAL_CELLTYPES
    )
    del xen_adata, X_xen_norm

    log('\n=== snRNA-seq ("single nuc", glial only) ===')
    sc_adata = sc.read(SC_PATH)
    sc_adata.obs["Subject"] = sc_adata.obs["Subject"].astype(str)
    sc_adata.obs["population"] = sc_adata.obs["population"].astype(str)
    sc_adata.obs["subpopulations"] = sc_adata.obs["subpopulations"].astype(str)
    log(f"snRNA-seq cells (all populations in this object): {sc_adata.n_obs}")

    sc_subtype, sc_celltype, sc_jsd = subtype_dispersion(
        sc_adata.obs, "population", "subpopulations", "Subject", "snRNA-seq (single nuc)", GLIAL_CELLTYPES
    )
    X_sc_norm = normalize_log1p(sc_adata.layers["counts"])
    sc_embed = embedding_based_divergence(
        X_sc_norm, sc_adata.obs, "population", "Subject", "snRNA-seq (single nuc)", rng, GLIAL_CELLTYPES
    )
    del sc_adata, X_sc_norm

    subtype_all = pd.concat([xen_subtype, sc_subtype], ignore_index=True)
    celltype_all = pd.concat([xen_celltype, sc_celltype], ignore_index=True).merge(
        pd.concat([xen_embed, sc_embed], ignore_index=True), on=["cell_type", "dataset"], how="outer"
    )
    jsd_all = pd.concat([xen_jsd, sc_jsd], ignore_index=True)

    subtype_all.to_csv(f"{OUT_DIR}/composition_divergence_glia_subtype.csv", index=False)
    celltype_all.to_csv(f"{OUT_DIR}/composition_divergence_glia_celltype_summary.csv", index=False)
    jsd_all.to_csv(f"{OUT_DIR}/composition_divergence_glia_pairwise_jsd.csv", index=False)

    log("\n=== per-subtype summary (sorted by dataset, cell type, descending SD) ===")
    log(str(subtype_all.sort_values(["dataset", "cell_type", "sd_proportion"], ascending=[True, True, False])))
    log("\n=== cell-type summary ===")
    log(str(celltype_all))
    log("DONE.")


if __name__ == "__main__":
    main()
