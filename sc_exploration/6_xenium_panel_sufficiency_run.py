"""
Reviewer-comment analysis: is the 366-gene Xenium panel sufficient to resolve the
glial subpopulations reported from snRNA-seq?

Restriction experiment: train a multinomial logistic regression on the snRNA-seq
glia reference using (A) all genes and (B) only genes in the Xenium panel, under
identical grouped (by donor) cross-validation, then compare per-subtype F1 /
confusion matrices. Also retrains the panel-gene model on all snRNA-seq data and
applies it to the real Xenium glial cells for an external-validation check.

This script is compute-heavy (266k cells x 33.6k genes classifier + inference on
~1M+ Xenium cells) and is meant to be run via SLURM (see 6_xenium_panel_sufficiency.sbatch),
not interactively in the notebook. The companion notebook
6_xenium_panel_sufficiency.ipynb only loads the outputs saved here and builds the figures.
"""
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import f1_score, confusion_matrix
from sklearn.preprocessing import StandardScaler
import joblib

GLIA_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
XENIUM_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

LABEL_COL = "subpopulations"
GROUP_COL = "Subject"
# Reviewer comment asks about GLIAL subpopulations specifically. `complete_glia_...h5ad`
# also carries immune/vascular/stromal contaminant clusters captured alongside the glia
# (population: Vascular, Fibroblasts, Lymphocytes, PM). We restrict the classification
# target to the actually-glial coarse populations so the experiment answers the question
# that was asked, rather than diluting it with non-glial cell types.
GLIAL_POPULATIONS = ["Oligodendrocytes", "Astrocytes", "OPCs", "Microglia", "EpCs"]

MIN_CELLS_PER_CLASS = 30
N_SPLITS = 5
RANDOM_STATE = 0
MAX_CELLS_PER_CLASS_FULLGENE = 3000  # cap applied to TRAIN folds only, full-gene model only
TARGET_SUM = 1e4

os.makedirs(OUT_DIR, exist_ok=True)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def normalize_log1p(mat, target_sum=TARGET_SUM):
    """Per-cell library-size normalization + log1p, computed on whatever gene set is passed in.
    Deliberately NOT fit on a shared library-size factor across gene sets: the panel-restricted
    matrix is normalized using panel-only depth, mirroring how Xenium data itself is normalized."""
    mat = sp.csr_matrix(mat, dtype=np.float32)
    counts_per_cell = np.asarray(mat.sum(axis=1)).ravel()
    counts_per_cell[counts_per_cell == 0] = 1.0
    scale = target_sum / counts_per_cell
    mat = mat.multiply(scale[:, None]).tocsr()
    mat.data = np.log1p(mat.data)
    return mat


def cap_per_class(idx, labels, max_n, rng):
    idx = np.asarray(idx)
    labels = np.asarray(labels)
    out = []
    for c in np.unique(labels):
        c_idx = idx[labels == c]
        if len(c_idx) > max_n:
            c_idx = rng.choice(c_idx, size=max_n, replace=False)
        out.append(c_idx)
    return np.concatenate(out)


def fit_scaler_clf(train_counts, train_y, max_iter=2000):
    """Normalize+log1p, then scale (no centering, keeps sparsity) -- unscaled log-normalized
    gene expression has wildly uneven feature ranges and stalls lbfgs convergence well before
    max_iter on the 33k-gene matrix. Scaler is fit on TRAIN only and reused at predict time."""
    Xtr = normalize_log1p(train_counts)
    scaler = StandardScaler(with_mean=False)
    Xtr = scaler.fit_transform(Xtr)
    clf = LogisticRegression(
        multi_class="multinomial", solver="lbfgs",
        class_weight="balanced", max_iter=max_iter, n_jobs=-1,
    )
    clf.fit(Xtr, train_y)
    return scaler, clf


def transform_predict(scaler, clf, counts):
    X = normalize_log1p(counts)
    X = scaler.transform(X)
    return clf.predict(X)


def fit_predict(train_counts, train_y, test_counts, max_iter=2000):
    scaler, clf = fit_scaler_clf(train_counts, train_y, max_iter=max_iter)
    return transform_predict(scaler, clf, test_counts)


def main():
    log("Loading snRNA-seq glia reference...")
    adata = sc.read(GLIA_PATH)
    adata.var_names_make_unique()

    log("Loading Xenium panel gene list (backed, obs/var only)...")
    xen = sc.read(XENIUM_PATH, backed="r")
    panel_genes = pd.Index(xen.var_names)
    del xen

    common_genes = panel_genes.intersection(adata.var_names)
    missing = panel_genes.difference(adata.var_names)
    log(f"Panel genes: {len(panel_genes)}; overlap with snRNA reference: {len(common_genes)}; missing: {len(missing)}")
    pd.Series(sorted(common_genes)).to_csv(f"{OUT_DIR}/common_genes.csv", index=False, header=["gene"])
    pd.Series(sorted(missing)).to_csv(f"{OUT_DIR}/missing_panel_genes.csv", index=False, header=["gene"])

    # --- restrict to genuinely glial populations ---
    n_before = adata.n_obs
    adata = adata[adata.obs["population"].isin(GLIAL_POPULATIONS)].copy()
    log(f"Restricted to glial populations {GLIAL_POPULATIONS}: {n_before} -> {adata.n_obs} cells")

    # --- class filtering ---
    counts = adata.obs[LABEL_COL].value_counts()
    keep_classes = counts[counts >= MIN_CELLS_PER_CLASS].index
    dropped = counts[counts < MIN_CELLS_PER_CLASS]
    log(f"Keeping {len(keep_classes)}/{len(counts)} subtypes (min {MIN_CELLS_PER_CLASS} cells).")
    if len(dropped):
        log(f"Dropped (too few cells):\n{dropped}")
    dropped.to_csv(f"{OUT_DIR}/dropped_classes.csv", header=["n_cells"])

    adata = adata[adata.obs[LABEL_COL].isin(keep_classes)].copy()
    adata.obs[LABEL_COL] = adata.obs[LABEL_COL].astype(str)

    y = adata.obs[LABEL_COL].to_numpy()
    groups = adata.obs[GROUP_COL].to_numpy()
    counts_raw = sp.csr_matrix(adata.layers["counts"])

    gene_idx_common = adata.var_names.isin(common_genes)
    panel_gene_order = list(adata.var_names[gene_idx_common])
    log(f"Panel-restricted matrix genes actually used: {gene_idx_common.sum()}")

    skf = StratifiedGroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_STATE)
    rng = np.random.default_rng(RANDOM_STATE)

    oof_pred_full = np.empty(len(y), dtype=object)
    oof_pred_panel = np.empty(len(y), dtype=object)

    for fold, (train_idx, test_idx) in enumerate(skf.split(np.zeros(len(y)), y, groups)):
        log(f"=== Fold {fold + 1}/{N_SPLITS}: train={len(train_idx)} test={len(test_idx)} ===")

        train_idx_full = cap_per_class(train_idx, y[train_idx], MAX_CELLS_PER_CLASS_FULLGENE, rng)
        log(f"  full-gene model: capped train set to {len(train_idx_full)} cells")
        oof_pred_full[test_idx] = fit_predict(
            counts_raw[train_idx_full], y[train_idx_full], counts_raw[test_idx]
        )

        log("  panel-gene model")
        oof_pred_panel[test_idx] = fit_predict(
            counts_raw[train_idx][:, gene_idx_common], y[train_idx],
            counts_raw[test_idx][:, gene_idx_common],
        )

    labels_sorted = sorted(np.unique(y))
    f1_full = f1_score(y, oof_pred_full.astype(str), labels=labels_sorted, average=None)
    f1_panel = f1_score(y, oof_pred_panel.astype(str), labels=labels_sorted, average=None)
    result_df = pd.DataFrame({"subtype": labels_sorted, "f1_full": f1_full, "f1_panel": f1_panel})
    result_df["delta_f1"] = result_df["f1_full"] - result_df["f1_panel"]
    result_df = result_df.sort_values("delta_f1", ascending=False)
    result_df.to_csv(f"{OUT_DIR}/per_subtype_f1.csv", index=False)

    cm_full = confusion_matrix(y, oof_pred_full.astype(str), labels=labels_sorted, normalize="true")
    cm_panel = confusion_matrix(y, oof_pred_panel.astype(str), labels=labels_sorted, normalize="true")
    np.save(f"{OUT_DIR}/confusion_matrix_full.npy", cm_full)
    np.save(f"{OUT_DIR}/confusion_matrix_panel.npy", cm_panel)
    pd.Series(labels_sorted).to_csv(f"{OUT_DIR}/confusion_matrix_labels.csv", index=False, header=["subtype"])

    macro_f1_full = f1_score(y, oof_pred_full.astype(str), average="macro")
    macro_f1_panel = f1_score(y, oof_pred_panel.astype(str), average="macro")
    log(f"Macro F1 -- full genes: {macro_f1_full:.3f} | panel genes ({gene_idx_common.sum()}): {macro_f1_panel:.3f}")

    pd.DataFrame({
        "cell_idx": adata.obs_names, "Subject": groups, "true": y,
        "pred_full": oof_pred_full.astype(str), "pred_panel": oof_pred_panel.astype(str),
    }).to_csv(f"{OUT_DIR}/oof_predictions.csv", index=False)

    # --- Part 3: final panel-gene classifier trained on ALL glial cells, applied to real Xenium ---
    log("Training final panel-gene classifier on all glial cells (no held-out split)...")
    final_scaler, final_clf = fit_scaler_clf(counts_raw[:, gene_idx_common], y)
    joblib.dump(final_clf, f"{OUT_DIR}/final_panel_classifier.joblib")
    joblib.dump(final_scaler, f"{OUT_DIR}/final_panel_scaler.joblib")
    joblib.dump(panel_gene_order, f"{OUT_DIR}/final_panel_genes_order.joblib")

    log("Loading real Xenium data (glial cells only) for external validation...")
    xen_full = sc.read(XENIUM_PATH)
    xen_full.var_names_make_unique()
    glial_mask = (xen_full.obs["level_1"] == "Glial").to_numpy()
    xen_glia = xen_full[glial_mask, panel_gene_order].copy()
    del xen_full
    log(f"Xenium glial cells: {xen_glia.n_obs}")

    pred_xen = transform_predict(final_scaler, final_clf, xen_glia.layers["raw"])

    xen_result = xen_glia.obs[["cell_subtype", "level_3", "level_2", "level_1", "sample", "Origin"]].copy()
    xen_result["predicted_subpopulation"] = pred_xen
    xen_result.to_csv(f"{OUT_DIR}/xenium_glia_predictions.csv")
    log("Saved Xenium external-validation predictions.")
    log("DONE.")


if __name__ == "__main__":
    main()
