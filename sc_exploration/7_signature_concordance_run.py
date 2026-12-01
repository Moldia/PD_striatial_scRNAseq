"""
Part 7: signature concordance between snRNA-seq and real Xenium glial subtypes.

For every glial subtype in each dataset, compute a mean-expression "signature" over the
366-gene panel (same common_genes.csv used throughout this notebook), then correlate every
snRNA-seq subtype signature against every Xenium subtype signature. Subtypes that are truly
resolvable on the panel should show a clean, near-diagonal concordance pattern (matched pairs
correlate highest); subtypes the panel can't tell apart should show broad, undifferentiated
correlation blocks. This is a label-free-of-the-classifier complement to Part 2/3 (correlation
of raw mean expression, not a trained classifier's predictions).
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

SC_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
XEN_PATH = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
OUT_DIR = "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency"

MIN_CELLS = 30
TARGET_SUM = 1e4

# Same draft crosswalk used in Part 3, for annotating "expected" matches on the heatmap.
CROSSWALK = {
    "MOL-A": {"Oligo", "WM-Oligos"}, "MOL-B": {"Oligo", "WM-Oligos"},
    "MOL-F": {"Oligo", "WM-Oligos"}, "MOL-G": {"Oligo", "WM-Oligos"},
    "immOL-A": {"Oligo", "COPs"}, "immOL-B": {"Oligo", "COPs"}, "immOL-C": {"Oligo", "COPs"},
    "PDAO-1": {"PDAOs"}, "PDAO-2": {"PDAOs"}, "PDAO-3": {"PDAOs"},
    "OPCs-A": {"OPCs"}, "OPCs-C": {"OPCs"}, "OPCs-D": {"OPCs"},
    "PDAOPCs": {"PDAOPCs"}, "COPs": {"COPs"},
    "A0": {"A0"}, "AR1": {"AR1"}, "AR2": {"AR2"}, "ARPs": {"ARP"},
    "SVZCs": {"SVZCs"}, "WMAs": {"WMA"}, "ECs": {"ECs"},
    "DAM": {"DAM"}, "M1": {"M1"}, "MH": {"MH"}, "MH_HSP": {"MH-HSP"},
}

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


def mean_signatures(X_norm, labels, min_cells):
    df = pd.DataFrame({"label": labels})
    counts = df["label"].value_counts()
    keep = [c for c in counts.index if counts[c] >= min_cells and keep_label(c)]
    sigs = {}
    for c in keep:
        mask = (labels == c)
        sigs[c] = np.asarray(X_norm[mask].mean(axis=0)).ravel()
    return sigs


def main():
    common_genes = pd.read_csv(f"{OUT_DIR}/common_genes.csv")["gene"].tolist()
    log(f"Common panel genes: {len(common_genes)}")

    log("Loading snRNA-seq glia reference...")
    sc_adata = sc.read(SC_PATH)
    sc_adata.var_names_make_unique()
    gene_idx_sc = sc_adata.var_names.isin(common_genes)
    panel_gene_order = list(sc_adata.var_names[gene_idx_sc])
    counts_sc = sp.csr_matrix(sc_adata.layers["counts"])[:, gene_idx_sc]
    X_sc_norm = normalize_log1p(counts_sc)
    y_sc = sc_adata.obs["subpopulations"].astype(str).to_numpy()
    sig_sc = mean_signatures(X_sc_norm, y_sc, MIN_CELLS)
    log(f"snRNA-seq subtypes retained: {len(sig_sc)} -> {sorted(sig_sc)}")

    log("Loading Xenium spatial data (glial cells only)...")
    xen_adata = sc.read(XEN_PATH)
    xen_adata.var_names_make_unique()
    xen_glial = xen_adata[xen_adata.obs["level_1"] == "Glial"].copy()
    xen_glial = xen_glial[:, panel_gene_order].copy()
    counts_xen = sp.csr_matrix(xen_glial.layers["raw"])
    X_xen_norm = normalize_log1p(counts_xen)
    y_xen = xen_glial.obs["level_3"].astype(str).to_numpy()
    sig_xen = mean_signatures(X_xen_norm, y_xen, MIN_CELLS)
    log(f"Xenium subtypes retained: {len(sig_xen)} -> {sorted(sig_xen)}")

    sc_labels = sorted(sig_sc)
    xen_labels = sorted(sig_xen)
    M_sc = np.vstack([sig_sc[c] for c in sc_labels])
    M_xen = np.vstack([sig_xen[c] for c in xen_labels])

    # Pearson correlation across genes between every snRNA-seq subtype and every Xenium subtype.
    M_sc_c = M_sc - M_sc.mean(axis=1, keepdims=True)
    M_xen_c = M_xen - M_xen.mean(axis=1, keepdims=True)
    num = M_sc_c @ M_xen_c.T
    denom = np.linalg.norm(M_sc_c, axis=1)[:, None] * np.linalg.norm(M_xen_c, axis=1)[None, :]
    corr = num / denom

    corr_df = pd.DataFrame(corr, index=sc_labels, columns=xen_labels)
    corr_df.to_csv(f"{OUT_DIR}/signature_concordance_matrix.csv")
    log(str(corr_df.round(2)))

    # Best-match summary: for each snRNA subtype, is its top-correlated Xenium subtype a
    # crosswalk-valid match?
    rows = []
    for c in sc_labels:
        best_xen = corr_df.loc[c].idxmax()
        best_r = corr_df.loc[c].max()
        expected = CROSSWALK.get(c, set())
        rows.append({
            "snRNA_subtype": c,
            "best_xenium_match": best_xen,
            "best_r": best_r,
            "expected_xenium_matches": ";".join(sorted(expected)) if expected else "(not in crosswalk)",
            "matches_crosswalk": (best_xen in expected) if expected else np.nan,
        })
    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(f"{OUT_DIR}/signature_concordance_best_match_summary.csv", index=False)
    log(str(summary_df))

    n_scored = summary_df["matches_crosswalk"].notna().sum()
    n_match = summary_df["matches_crosswalk"].sum()
    log(f"\nOf {n_scored} snRNA subtypes with a crosswalk entry, "
        f"{n_match}/{n_scored} ({n_match / n_scored:.1%}) have their single "
        f"highest-correlated Xenium subtype fall inside the expected crosswalk set.")

    log("DONE.")


if __name__ == "__main__":
    main()
