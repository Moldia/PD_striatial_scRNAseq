"""Generates the revision notebooks (one per analysis) from a single spec so their structure stays consistent.
Notebooks call the tested functions in ../scripts and display the tables/figures they produce.
Run: python _build_notebooks.py ; execute with slurm/run_notebooks.sbatch (jupyter nbconvert --execute --inplace).
"""
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).parent
SETUP = """import sys, importlib
from pathlib import Path
import pandas as pd
from IPython.display import display, Image, Markdown
pd.set_option('display.max_columns', 60); pd.set_option('display.width', 250)
REV = Path('/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision')
sys.path.insert(0, str(REV / 'scripts'))
R = REV / 'results'; F = REV / 'figures'"""


def nb(title, comments, aim, methods, cells, kernel="rapids"):
    n = nbf.v4.new_notebook()
    n.metadata["kernelspec"] = {"name": kernel, "display_name": kernel, "language": "python"}
    md = f"# {title}\n\n**Reviewer comments addressed:** {comments}\n\n**Aim.** {aim}\n\n**Methods.** {methods}\n\n" \
         f"Code: see the corresponding script in `revision/scripts/`. Changes vs the original workflow: `revision/reports/CHANGELOG.md`."
    n.cells = [nbf.v4.new_markdown_cell(md), nbf.v4.new_code_cell(SETUP)]
    for kind, src in cells:
        n.cells.append(nbf.v4.new_markdown_cell(src) if kind == "md" else nbf.v4.new_code_cell(src))
    return n


SPECS = {
"01_metadata_covariates.ipynb": nb(
    "01 · Donor metadata, Extended Data Table 1 and covariates",
    "R1.1 (metadata), R1.2 (age), R1.3 (Thal/CVD), R1.4 (Braak/incidental LBD), R1.10 (nigral loss), R1.18 (DBS/sepsis), R1 minor 2-3, R3 P12/P22",
    "Harmonise the updated metadata, build Extended Data Table 1, recompute age statistics and compare covariates between PD and controls.",
    "`common.load_metadata()` harmonises the sheet; `01_metadata_covariates.main()` runs MWU/Fisher tests with BH correction.",
    [("code", "m01 = importlib.import_module('01_metadata_covariates'); m01.main()"),
     ("md", "## Extended Data Table 1 (draft)"),
     ("code", "display(pd.read_csv(R/'01_metadata/extended_data_table1_donors.csv', index_col=0))"),
     ("md", "## Age (R1.2)"),
     ("code", "display(pd.read_csv(R/'01_metadata/age_summary.csv')); display(pd.read_csv(R/'01_metadata/age_tests.csv'))"),
     ("md", "## Coverage and PD vs control comparisons"),
     ("code", "display(pd.read_csv(R/'01_metadata/coverage_by_condition.csv', index_col=0)); display(pd.read_csv(R/'01_metadata/condition_vs_covariates.csv'))")]),
"02_cell_module_scores.ipynb": nb(
    "02 · Per-cell UPR / Reactive module scores (astrocytes, microglia)",
    "input for 03 (R1.13, R2.4a)",
    "Score every astrocyte and microglia with the snRNA Hotspot UPR/Reactive modules used in the multiregion analysis.",
    "Heavy step (16 GB object) run on SLURM: `sbatch slurm/02_cell_module_scores.sbatch`. This notebook inspects the output and the module specificity (AUROC vs subtype labels).",
    [("code", "RERUN = False\nif RERUN:\n    importlib.import_module('02_cell_module_scores').main()\ncs = pd.read_parquet(R/'02_cell_scores/glia_astro_micro_cell_scores.parquet')\ndisplay(pd.read_csv(R/'02_cell_scores/module_gene_overlap.csv'))"),
     ("md", "## Module specificity (AUROC for the target subtype)"),
     ("code", "from sklearn.metrics import roc_auc_score\nrows=[]\nfor ct, (u, r) in {'Astrocytes': ('AR1','AR2'), 'Microglia': ('MH_HSP','M1')}.items():\n    x = cs[cs.population==ct]\n    for s in [c for c in x.columns if c.startswith('score_') and x[c].notna().all()]:\n        rows.append(dict(celltype=ct, score=s, AUC_UPR_subtype=roc_auc_score(x.subpopulations==u, x[s]), AUC_Reactive_subtype=roc_auc_score(x.subpopulations==r, x[s])))\ndisplay(pd.DataFrame(rows).round(3))")]),
"03_donor_classification_robustness.ipynb": nb(
    "03 · Robustness of the snRNA-seq donor classification (UPR / Reactive / Other)",
    "R1.13 (exclusivity, power), R3 major (group statistics), R2.4a (technical robustness), R1.8 (donor effects)",
    "Redefine the snRNA donor groups per donor x region unit using 11 independent schemes and a consensus; report unclassifiable units.",
    "Schemes S0-S8 (see script header). Consensus = astrocyte-based schemes, >= 2/3 agreement. Runs in ~5 min.",
    [("code", "importlib.import_module('03_donor_classification_robustness').main()"),
     ("md", "## Units x schemes"),
     ("code", "display(Image(F/'03_classification/units_x_schemes_heatmap.png'))\ndisplay(Image(F/'03_classification/S1_threshold_grid_group_sizes.png'))"),
     ("md", "## Claims under each scheme"),
     ("code", "display(pd.read_csv(R/'03_classification/claims_by_scheme.csv'))\ndisplay(pd.read_csv(R/'03_classification/upr_reactive_anticorrelation.csv'))\ndisplay(pd.read_csv(R/'03_classification/S8_subsampling_curve.csv'))"),
     ("md", "## Intra-donor (putamen vs caudate) and astro vs microglia concordance"),
     ("code", "display(pd.read_csv(R/'03_classification/putamen_vs_caudate_final_group.csv'))\ndisplay(pd.read_csv(R/'03_classification/astro_vs_microglia_scorecall_concordance.csv'))")]),
"04_group_sensitivity_v1.ipynb": nb(
    "04 · Sensitivity analyses and comparison with v1 donor groups",
    "R1.2-R1.4, R1.18 (flagged donors), R3 major (statistics), R2 minor 4 (sex)",
    "Test whether PD enrichment, sex bias and covariate independence of the revised groups survive removal of flagged donors; compare with v1 labels.",
    "Fisher/chi2 tests with BH correction; donor-level summary of unit labels.",
    [("code", "importlib.import_module('04_group_sensitivity_and_v1_comparison').main()"),
     ("code", "display(pd.read_csv(R/'04_group_sensitivity/sensitivity_claims.csv'))\ndisplay(pd.read_csv(R/'04_group_sensitivity/v1_vs_revised_labels.csv'))\ndisplay(pd.read_csv(R/'04_group_sensitivity/covariates_by_group.csv'))\ndisplay(pd.read_csv(R/'04_group_sensitivity/donor_level_groups.csv'))")]),
"05_de_mast_pseudobulk.ipynb": nb(
    "05 · Covariate-aware differential expression (MAST + pseudobulk)",
    "R1.9 (Wilcoxon → covariate-aware DE), R3 P22 (age/sex/PMI/bank as covariates), R1.15/Fig 4 DEG partition",
    "Replace cell-level Wilcoxon DE by MAST (fixed and donor-random-effect models) with age, sex, PMI, brain bank and CDR; check with edgeR pseudobulk.",
    "Inputs prepared by `05a_prepare_de_inputs.py`; models fitted by `05b_mast_edger.R` (SLURM array, 4 cell types x 2 regions x 3 comparisons); summarised by `05c_summarise_de.py`.",
    [("code", "display(pd.read_csv(R/'05_de/inputs/inputs_summary.csv'))"),
     ("code", "m05 = importlib.import_module('05c_summarise_de'); m05.main()"),
     ("code", "for f in sorted((R/'05_de/summary').glob('*.csv')):\n    display(Markdown(f'### {f.name}')); display(pd.read_csv(f).head(60))"),
     ("code", "for f in sorted((F/'05_de').glob('*.png')):\n    display(Markdown(f'### {f.name}')); display(Image(f))")]),
"06_external_validation.ipynb": nb(
    "06 · External validation in independent PD datasets",
    "R1.12 (additional datasets incl. reviewer PMIDs 34919646, 35513515, 39475571; Kamath citation), R2.4a (technical covariates), R2.4b (brain-wide claim), R1.13",
    "Score the same UPR/Reactive modules in public PD snRNA-seq datasets and test PD association, programme co-occurrence, UPR-Reactive anticorrelation (also after technical regression) and intra-donor cross-region consistency (with a random gene-set null).",
    "Per-dataset build + annotation + scoring: `06a_external_build_and_score.py` (SLURM array). Summary: `06b_external_summary.py`. Null model: `06c_fullard_consistency_null.py`. Datasets: Xu 2023 putamen (GSE161045), Zhu 2024 PFC (GSE202210), Wang 2024 SN (GSE184950), Smajic 2022 midbrain (GSE157783), Kamath 2022 SN (GSE178265, DAPI fraction), Martirosyan 2024 SN (local), Fullard 2024 multiregion (local), plus this study.",
    [("code", "for d in sorted((R/'06_external').glob('*/celltype_qc.csv')):\n    display(Markdown(f'### marker-based annotation: {d.parent.name}')); display(pd.read_csv(d))"),
     ("code", "importlib.import_module('06b_external_summary').main()"),
     ("code", "S = pd.read_csv(R/'06_external/summary/external_summary.csv'); display(S.round(3))"),
     ("md", "## Intra-donor consistency across regions (Fullard) and random gene-set null"),
     ("code", "display(pd.read_csv(R/'06_external/summary/fullard_intra_donor_region_consistency.csv').round(3))\nnp_ = R/'06_external/summary/fullard_consistency_null.csv'\nif np_.exists(): display(pd.read_csv(np_).round(3))"),
     ("code", "for f in sorted((F/'06_external').glob('*.png')):\n    display(Markdown(f'### {f.name}')); display(Image(f))")]),
"08_composition_and_extras.ipynb": nb(
    "08 · Composition tests with BH correction and smaller checks",
    "R3 (multiple testing of composition), R2 minor 1 (DAM group), R2 minor 2 (SVZCs), R3 minor (lymphocytes), R1.10 (nigral loss vs glial states)",
    "Redo PD-vs-control composition (CLR + MWU per region, as originally) with BH across all tests; DAM and other states by revised donor group; lymphocytes; SN pallor / LB density vs glial state abundance.",
    "`08_composition_and_extras.py` (obs only).",
    [("code", "importlib.import_module('08_composition_and_extras').main()"),
     ("code", "for f in sorted((R/'08_composition').glob('*.csv')):\n    display(Markdown(f'### {f.name}')); display(pd.read_csv(f).round(4))")]),
"09_upr_branch_hspa5.ipynb": nb(
    "09 · UPR branch genes and HSPA5 per subpopulation",
    "R2.2 (UPR wording, HSPA5/BiP absent from branch panel)",
    "Describe sensor, HSPA5 and branch-target transcripts per subpopulation and donor group (descriptive; transcripts do not measure branch activation).",
    "`09_upr_branch_hspa5.py` (SLURM: `slurm/09_upr_branch_hspa5.sbatch`).",
    [("code", "for f in sorted((R/'09_upr_branch').glob('*.csv')):\n    display(Markdown(f'### {f.name}')); display(pd.read_csv(f, index_col=0).round(3))"),
     ("code", "for f in sorted((F/'09_upr_branch').glob('*.png')):\n    display(Markdown(f'### {f.name}')); display(Image(f))")]),
"07_prior_crossmodal_panel_results.ipynb": nb(
    "07 · Collected results of analyses run before 2026-10-13 (cross-modality and Xenium panel)",
    "R1.6 (panel sufficiency), R1.8 (snRNA vs Xenium frequencies), R1.11 (silhouette), R1.14",
    "Gather the outputs of sc_exploration/6*-8* and the snRNA-vs-Xenium cross-validation so they are cited from one place. No re-computation.",
    "Reads CSV/PNG outputs in sc_exploration/results/xenium_panel_sufficiency and the cross-validation tables on lustre.",
    [("code", "P = Path('/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/sc_exploration/results/xenium_panel_sufficiency')\nD = Path('/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas')"),
     ("md", "## R1.8 — subtype frequency, snRNA-seq vs Xenium (same donors)"),
     ("code", "for f in ['subtype_proportion_correlation_subject_pooled.csv','subtype_proportion_correlation_subject_region.csv','subtype_proportion_PD_vs_control_concordance.csv']:\n    display(Markdown(f'### {f}')); display(pd.read_csv(D/f))"),
     ("md", "## R1.6 — panel restriction experiment, silhouette, signature concordance"),
     ("code", "for f in ['per_subtype_f1.csv','per_subtype_silhouette_harmony.csv','signature_concordance_best_match_summary.csv','composition_divergence_glia_celltype_summary.csv']:\n    display(Markdown(f'### {f}')); display(pd.read_csv(P/f))"),
     ("code", "for f in ['fig_per_subtype_f1.png','fig_confusion_matrices.png','fig_signature_concordance_heatmap.png','fig_astro_independent_umap.png','fig_composition_divergence.png']:\n    display(Markdown(f'### {f}')); display(Image(P/f))")]),
"19_braak_columns_metadata_v2.ipynb": nb(
    "19 · Braak columns after metadata v2 (legacy 'Braak Stage' deprecated)",
    "R1.4 (Braak distribution, incidental LB), R1.10 (stage vs glial states), R3 major (clinical meaning), Xenium sources of variation",
    "Metadata v2 (Human_Samples_Combined_Metadata_v2.xlsx, 2026-10-14) deprecates the legacy 'Braak Stage' column (tau stage for Harvard, Lewy stage for UK-BB). Quantify what that column encoded and redo every Braak-based analysis with LBD Braak and NFT Braak.",
    "`19_braak_columns.py` (snRNA composition and donor groups vs stage) and `19b_xenium_sources_of_variation_v2.py` (GloScope kNN benchmark with v2 covariates). Run by `slurm/metadata_v2_rerun.sbatch`.",
    [("md", "## What the legacy column encoded"),
     ("code", "display(pd.read_csv(R/'19_braak/legacy_concordance_summary.csv'))"),
     ("md", "## snRNA composition and donor groups across stages"),
     ("code", "display(Image(F/'19_braak/F23_braak_columns_v2.png'))\nr = pd.read_csv(R/'19_braak/composition_vs_stage_spearman.csv')\ndisplay(r[(r.region=='Both') & (r.q_bh_within_column_region<0.1)].sort_values(['stage_column','p']).round(4))\ndisplay(pd.read_csv(R/'19_braak/group_vs_stage_tests.csv').round(4))\ndisplay(pd.read_csv(R/'19_braak/pd_donors_per_lbd_braak_stage.csv'))"),
     ("md", "## Xenium (GloScope) sources of variation with v2 metadata"),
     ("code", "display(Image(F/'19_braak/F24_xenium_sources_of_variation_v2.png'))\ndisplay(pd.read_csv(R/'19_braak/xenium_metadata_old_vs_v2.csv'))\ndisplay(pd.read_csv(R/'19_braak/xenium_sources_of_variation_v2.csv'))\ndisplay(pd.read_csv(R/'19_braak/xenium_spatial_groups_vs_stage.csv').round(3))")]),
}

if __name__ == "__main__":
    # Only (re)write notebooks named on the command line, or those that do not exist yet,
    # so executed notebooks (with saved outputs) are never overwritten by accident.
    import sys
    targets = sys.argv[1:] or [n for n in SPECS if not (HERE / n).exists()]
    for name in targets:
        nbf.write(SPECS[name], HERE / name)
        print("wrote", name)
