"""38c. Old (layers['counts']) vs new (counts rebuilt from X) oligodendrocyte, astrocyte and EpC results (step-38 audit).

Old results: results/_superseded_2026-10-21_oligo_counts/ (copied before the re-run). Writes
results/38_counts_audit/old_vs_new_<table>.csv (summary tables, oligodendrocyte rows, old and new side by side) and
old_vs_new_de_genes.csv (per DE result: genes tested, DEGs, overlap of DEG sets, Spearman of log fold changes).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

OLD = RESULTS / "_superseded_2026-10-21_oligo_counts"
OUT = RESULTS / "38_counts_audit"
CELLTYPES = ("Oligodendrocytes", "Astrocytes", "EpCs")
STATES = {"MOL-A", "MOL-B", "MOL-F", "MOL-G", "PDAO-1", "PDAO-2", "PDAO-3", "immOL-A", "immOL-B", "immOL-C",
          "A0", "AR1", "AR2", "ARPs", "WMAs", "SVZCs", "ECs"}
TABLES = ["05_de/summary/deg_counts.csv", "28_fig4_de/deg_counts_mast_re_vs_edger.csv",
          "28_fig4_de/deg_counts_by_tier_mast_re.csv", "13_pd_vs_control/mast_variant_deg_counts.csv",
          "13_pd_vs_control/summary_dilution.csv", "13_pd_vs_control/summary_variants.csv",
          "20_amyloid/amyloid_deg_counts.csv", "20_amyloid/limma_deg_counts.csv", "20_amyloid/amyloid_camera.csv",
          "35_th/th_depletion_gene_counts.csv", "35_th/th_depletion_camera.csv",
          "24_braak_stage/limma/Oligodendrocytes__braak45_vs_3_camera.csv", "24_braak_stage/limma/Astrocytes__braak45_vs_3_camera.csv",
          "24_braak_stage/module_shift_braak45_vs_3.csv",
          "31_cell_communication/differential_summary.csv", "31_cell_communication/interaction_counts.csv",
          "36_mofacell/variance_explained.csv", "36_mofacell/factor_associations.csv", "36_mofacell/refits.csv",
          "16_module_consistency/this_study_striatum__coherence.csv", "16_module_consistency/this_study_striatum__pd_association.csv",
          "16_module_consistency/this_study_striatum__random_nulls_summary.csv", "17_reproducibility/scorecard_long.csv",
          "30_astro_microglia_unbiased/rrho_summary.csv", "30_astro_microglia_unbiased/topN_overlap.csv",
          "30_astro_microglia_unbiased/gsea_pair_concordance.csv", "30_astro_microglia_unbiased/donor_group_astro_micro_correlation.csv",
          "35_alt_reactivity/geneset_effects.csv", "35_alt_reactivity/geneset_pooled.csv",
          "12_covariates/E_technical_qc_by_group.csv", "12_covariates/C_covariate_prediction_auc.csv"]
WHOLE = ("31_cell_communication/differential_summary.csv", "36_mofacell/", "24_braak_stage/", "16_", "17_", "30_", "35_alt",
         "12_")


def is_affected(df):
    s = df.astype(str)
    return s.apply(lambda c: c.str.contains("|".join(CELLTYPES)) | c.isin(STATES)).any(axis=1)


def side_by_side(rel):
    o, n = pd.read_csv(OLD / rel), pd.read_csv(RESULTS / rel)
    if o.columns[0].startswith("Unnamed"):
        o, n = o.rename(columns={o.columns[0]: "row"}), n.rename(columns={n.columns[0]: "row"})
    if not rel.startswith(WHOLE):
        o, n = o[is_affected(o).values], n[is_affected(n).values]
    num = [c for c in o.columns if pd.api.types.is_numeric_dtype(o[c]) and c in n]
    key = [c for c in o.columns if c not in num and c in n]
    if rel.endswith("camera.csv"):   # gene-set rows: compare p values only
        num = [c for c in num if c in ("PValue", "FDR", "NGenes", "Correlation")]
        key = [c for c in key if c != "Direction"]
        o, n = o.rename(columns={"Direction": "dir"}), n.rename(columns={"Direction": "dir"})
        num += ["dir"]
    m = o[key + num].merge(n[key + num], on=key, how="outer", suffixes=("_old", "_new"))
    return m[key + [f"{c}_{s}" for c in num for s in ("old", "new")]]


def de_files():
    rows = []
    for d, pat in [("05_de/out", "{ct}_*__MAST_*.csv"), ("05_de/out_edger", "{ct}_*.csv"),
                   ("13_pd_vs_control", "{ct}_*__V*.csv"), ("13_pd_vs_control/mast_variants", "{ct}_*.csv"),
                   ("13_pd_vs_control/mast_fast", "{ct}_*.csv"), ("20_amyloid/limma", "{ct}*.csv"),
                   ("24_braak_stage/limma", "{ct}__*_limma.csv"), ("35_th/de", "{ct}*.csv")]:
        for f in sorted(f for ct in CELLTYPES for f in (OLD / d).glob(pat.format(ct=ct))):
            nf = RESULTS / d / f.name
            if not nf.exists():
                rows.append(dict(file=f"{d}/{f.name}", status="missing in new"))
                continue
            o, n = pd.read_csv(f), pd.read_csv(nf)
            g = "primerid" if "primerid" in o else ("gene" if "gene" in o else o.columns[0])
            lfc = next((c for c in ["logFC", "log2FoldChange"] if c in o), None)
            q = next((c for c in ["padj", "FDR", "adj.P.Val"] if c in o), None)
            if lfc is None or q is None:
                continue
            for part in ([None] if "model" not in o else sorted(o["model"].dropna().unique())):
                oo = o if part is None else o[o["model"] == part]
                nn = n if part is None else n[n["model"] == part]
                oo, nn = oo.drop_duplicates(g).set_index(g), nn.drop_duplicates(g).set_index(g)
                deg = lambda x: set(x.index[(x[q] < 0.05) & (x[lfc].abs() > 0.25)])   # noqa: E731
                do, dn = deg(oo), deg(nn)
                common = oo.index.intersection(nn.index)
                rho = pd.Series(oo.loc[common, lfc]).corr(pd.Series(nn.loc[common, lfc]), method="spearman")
                rows.append(dict(file=f"{d}/{f.name}", model=part, n_tested_old=len(oo), n_tested_new=len(nn),
                                 n_deg_old=len(do), n_deg_new=len(dn), n_deg_both=len(do & dn),
                                 n_up_old=int((oo.loc[list(do), lfc] > 0).sum()), n_up_new=int((nn.loc[list(dn), lfc] > 0).sum()),
                                 spearman_logfc=rho, n_common_genes=len(common)))
    return pd.DataFrame(rows)


def main():
    for rel in TABLES:
        if not (OLD / rel).exists() or not (RESULTS / rel).exists():
            print("skip (missing):", rel, flush=True)
            continue
        t = side_by_side(rel)
        name = rel.replace("/", "__").replace(".csv", "")
        t.to_csv(OUT / f"old_vs_new_{name}.csv", index=False)
        print(f"\n### {rel}\n" + t.head(40).to_string(index=False), flush=True)
    d = de_files()
    d.to_csv(OUT / "old_vs_new_de_genes.csv", index=False)
    print("\n### DE files\n" + d.round(3).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
