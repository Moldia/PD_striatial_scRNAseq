#!/bin/bash
# Re-run the whole revision analysis on SLURM, in dependency order.
#   bash run_all.sh            # everything (≈1–2 days, dominated by the MAST array 05b)
#   bash run_all.sh outputs    # only figures, report, deck, panels page, notebooks and the PDF audit
#   DRY=1 bash run_all.sh      # print the sbatch commands without submitting
# Stage map and inputs/outputs: docs/history/revision_step_table_2026.md. Original (pre-revision) analyses: ../README.md.
set -euo pipefail
cd "$(dirname "$0")"
MODE=${1:-all}
sub() {  # sub <after-ids (colon-separated or empty)> <sbatch args...>  -> prints job id
  local dep=$1; shift
  local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep"
  if [ -n "${DRY:-}" ]; then echo "sbatch $d $*" >&2; echo "DRY$RANDOM"; else sbatch --parsable $d "$@"; fi
}
py() { local dep=$1 name=$2; shift 2; sub "$dep" -J "$name" slurm/run_py.sbatch "$@"; }

if [ "$MODE" = "all" ]; then
  # 1. donor metadata (Human_Samples_Combined_Metadata_v2.xlsx)
  j01=$(py "" s01_meta analysis/02_donor_metadata/01_metadata_covariates.py)
  # 2-4. per-cell module scores -> donor x region classification -> sensitivity
  j02=$(sub "$j01" slurm/02_cell_module_scores.sbatch)
  j03=$(sub "$j02" slurm/03_donor_classification_robustness.sbatch)
  j04=$(py "$j03" s04_sens analysis/06_donor_stratification/04_group_sensitivity_and_v1_comparison.py)
  # 5. differential expression (pseudobulk + MAST) and PD-vs-control dilution
  j05a=$(sub "$j03" slurm/05a_prepare_de_inputs.sbatch)
  j05b=$(sub "$j05a" slurm/05b_mast_edger_array.sbatch)
  j05d=$(sub "$j05a" slurm/05d_edger_array.sbatch)
  j05c=$(py "$j05b:$j05d" s05c_desum analysis/07_differential_expression/05c_summarise_de.py)
  j13a=$(sub "$j05a" slurm/13a_pd_vs_control_array.sbatch)
  j13c=$(sub "$j05a" slurm/13c_mast_fast_array.sbatch)
  j13b=$(py "$j13a:$j13c" s13b_dilution analysis/07_differential_expression/13b_pd_vs_control_summary.py)
  # 6. external cohorts, Fullard projection checks, module consistency and random-gene-set nulls
  j06a=$(sub "" slurm/06a_external_array.sbatch)
  j06b=$(py "$j06a" s06b_ext analysis/13_multiregion_and_external_cohorts/06b_external_summary.py)
  j06c=$(sub "" slurm/06c_fullard_consistency_null.sbatch)
  j14=$(sub "$j06a" slurm/14_fullard_projection_array.sbatch)
  j16=$(sub "$j06a" slurm/16_module_consistency_array.sbatch)
  j16b=$(sub "$j16" slurm/16b_random_nulls_array.sbatch)
  j17=$(py "$j16b" s17_score analysis/13_multiregion_and_external_cohorts/17_reproducibility_scorecard.py)
  # 7. composition, UPR branch, covariates, Braak columns, Xenium sources of variation
  j08=$(py "$j03" s08_comp analysis/04_composition/08_composition_and_extras.py)
  j09=$(sub "$j03" slurm/09_upr_branch_hspa5.sbatch)
  j12=$(sub "$j03" slurm/12_covariates_explain_groups.sbatch)
  j19=$(py "$j03" s19_braak analysis/11_neuropathology_and_clinical/19_braak_columns.py)
  j19b=$(py "$j01" s19b_xen analysis/06_donor_stratification/19b_xenium_sources_of_variation_v2.py)
  # 8. amyloid (Thal) and the programmes: donor-level tests, expression vs amyloid (edgeR + camera), summary
  j20=$(py "$j03" s20_amy analysis/11_neuropathology_and_clinical/20_amyloid_thal.py)
  j20b=$(sub "$j20:$j05a" slurm/20b_amyloid_edger_array.sbatch)
  j20c=$(py "$j20b" s20c_amy analysis/11_neuropathology_and_clinical/20c_amyloid_summary.py)
  j22=$(sub "$j20:$j05a" slurm/22_amyloid_limma_array.sbatch)
  j22b=$(sub "$j22" -J s22b_amy -c 4 slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/22b_amyloid_de_plots.py)
  j23=$(sub "$j22:$j05d" -J s23_amyre -c 4 --mem=128G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py)
  j24=$(sub "$j03:$j02" -J s24_stage --mem=64G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24_braak_stage_contrasts.py)
  j24b=$(sub "$j24:$j05a" slurm/24b_braak_stage_array.sbatch)
  j26a=$(sub "" -J s26a_panel -c 8 --mem=180G -t 12:00:00 slurm/run_py.sbatch analysis/15_snRNAseq_vs_xenium/26a_panel_sufficiency_snrna.py)
  j26b=$(sub "" -J s26b_xen -c 8 --mem=200G -t 12:00:00 slurm/run_py.sbatch analysis/15_snRNAseq_vs_xenium/26b_panel_transfer_xenium.py)
  j26c=$(sub "$j26a:$j26b" -J s26c_fig --mem=16G slurm/run_py.sbatch analysis/15_snRNAseq_vs_xenium/26c_panel_sufficiency_figure.py)
  j24d=$(sub "$j24b" -J s24d_genes -c 4 --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24d_braak_stage_genes.py)
  j24c=$(sub "$j24d" -J s24c_fig --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py)
  j21=$(sub "$j03" -J s21_vent --mem=96G slurm/run_py.sbatch analysis/12_vascular_immune_and_ventricle/21_ventricle_niche.py)
  # R2 minor 2: SVZCs (caudate) — inputs + scores, DE array (MAST + edgeR), summary/figure F44 (Response Figure 26)
  j41a=$(sub "$j03:$j02" -J s41a_svzc --mem=96G slurm/run_py.sbatch analysis/12_vascular_immune_and_ventricle/41a_svzc_prepare.py)
  j41de=$(sub "$j41a" slurm/41_svzc_de_array.sbatch)
  j41b=$(py "$j41de" s41b_svzc analysis/12_vascular_immune_and_ventricle/41b_svzc_summary.py)
  # R3 major 1: neurons in the Xenium spatial donor groups — tables, GloScope with/without neurons, summary F48 (Response Figure 28)
  j44a=$(sub "" slurm/44_xenium_neurons_array.sbatch)
  j44b=$(sub "$j44a" -J s44b_neur --mem=96G slurm/run_py.sbatch analysis/06_donor_stratification/44b_xenium_neurons_summary.py)
  j48=$(sub "$j01" -J s48_fig1d --mem=64G slurm/run_py.sbatch analysis/03_subclustering_and_annotation/48_fig1d_summary.py)   # Fig. 1D, LBD Braak
  j49a=$(sub "" -J s49a_prep --mem=96G -c 8 slurm/run_py.sbatch analysis/03_subclustering_and_annotation/49a_fig1bc_prepare.py)   # Fig. 1B/C inputs (UMAP from X_pca)
  j49=$(sub "$j49a" -J s49b_fig -c 2 --mem=16G slurm/run_py.sbatch analysis/03_subclustering_and_annotation/49b_fig1bc_figure.py)  # Fig. 1B UMAP + frequencies, 1C dot plot
  j50a=$(sub "" -J s50a_xen --mem=64G -c 2 slurm/run_py.sbatch analysis/14_spatial_maps_and_domains/50a_xenium_domains_prepare.py)   # Xenium cells + coordinates
  j50=$(sub "$j50a" -J s50b_fig --mem=48G -c 2 slurm/run_py.sbatch analysis/14_spatial_maps_and_domains/50b_fig1fgh_figure.py)  # Fig. 1F spatial, 1G/1H domains
  j52=$(sub "$j19" -J s52_fig6 -c 2 --mem=24G slurm/run_py.sbatch analysis/13_multiregion_and_external_cohorts/52_fig6bc_figure.py)   # Fig. 6B Braak CLR, 6C schematic
  j53=$(sub "$j03" -J s53_fig4 -c 2 --mem=24G slurm/run_py.sbatch analysis/06_donor_stratification/53_fig4bef_figure.py)   # Fig. 4B spatial groups, 4E consensus, 4F composition
  AFTER="$j04:$j05c:$j13b:$j06b:$j06c:$j14:$j17:$j08:$j09:$j12:$j19:$j19b:$j20c:$j22b:$j23:$j24c:$j26c:$j21:$j41b:$j44b:$j48:$j49:$j50:$j52:$j53"
else
  AFTER=""
fi

# 9. outputs: figures -> report -> deck -> panels page -> assembled Response Figures -> notebooks -> PDF audit
jf=$(py "$AFTER" s10_figs analysis/16_figures_tables_reports/10_report_figures.py)
jr=$(py "$jf" s11_report analysis/16_figures_tables_reports/11_build_report_html.py)
jd=$(ENV=deck py "$jf" s15_deck analysis/16_figures_tables_reports/15_build_deck.py)
jp=$(py "$jf" s18_panels analysis/16_figures_tables_reports/18_build_response_panels_html.py)
j30=$(py "$AFTER" s30_cls analysis/06_donor_stratification/30_classification_schemes_figure.py)
# striatal TH IHC: 35a rebuilds metadata v3 (= v2 + TH columns) that common.load_metadata() reads; 35b = analysis
j35a=$(py "$AFTER" s35a_th analysis/02_donor_metadata/35a_th_metadata.py)
j35b=$(py "$j35a" s35b_th analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py)
j35c=$(py "$AFTER" s35c_nig analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py)
# TH depletion vs pseudobulk expression (limma-voom, 4 cell types; light, one job) -> GSEA + figure
j35d=$(sub "$j35b" -J s35d_thde -p cpu_p --qos=cpu_normal -t 01:00:00 -c 2 --mem=16G --wrap "for ct in Astrocytes Microglia Oligodendrocytes OPCs; do ~/.local/share/mamba/envs/mast_rev/bin/Rscript analysis/11_neuropathology_and_clinical/35d_th_de.R \$ct results/35_th/de; done")
j35e=$(py "$j35d" s35e_thde analysis/11_neuropathology_and_clinical/35e_th_de_summary.py)
# R1.15 MOFAcell (env liana): pseudobulk views -> MOFA (+3 robustness refits) -> analysis -> figure F39
LIANA=~/miniconda3/envs/liana/bin/python
j36a=$(sub "$AFTER" -J s36a_pb -p cpu_p --qos=cpu_normal -t 01:00:00 -c 4 --mem=120G --wrap "$LIANA analysis/10_multicellular_factors/36a_mofacell_pseudobulk.py")
j36b=$(sub "$j36a" -J s36b_mofa -p cpu_p --qos=cpu_normal -t 02:00:00 -c 8 --mem=64G --wrap "$LIANA analysis/10_multicellular_factors/36b_mofacell_run.py && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 2000 10 7 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 3000 15 1337 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 5000 10 42")
j36c=$(sub "$j36b" -J s36c_mofa -p cpu_p --qos=cpu_normal -t 01:00:00 -c 4 --mem=48G --wrap "$LIANA analysis/10_multicellular_factors/36c_mofacell_analysis.py")
j36d=$(py "$j36c" s36d_mofa analysis/10_multicellular_factors/36d_mofacell_figure.py)
# R2.1 genetics (brain-bank WGS / NeuroBooster / LRRK2 array in genetics_uk_import/) -> Response Figure 21
j39a=$(py "$AFTER" s39a_gen analysis/11_neuropathology_and_clinical/39a_genetics_carrier.py)
j39b=$(py "$j39a" s39b_gen analysis/11_neuropathology_and_clinical/39b_genetics_figure.py)
jrf=$(ENV=deck py "$jf:$j30:$j35b:$j35c:$j35e:$j36d:$j39b" s25_rf analysis/16_figures_tables_reports/25_assemble_response_figures.py)
jn=$(sub "$jf" slurm/run_notebooks.sbatch 01_metadata_covariates.ipynb 02_cell_module_scores.ipynb \
      03_donor_classification_robustness.ipynb 04_group_sensitivity_v1.ipynb 05_de_mast_pseudobulk.ipynb \
      06_external_validation.ipynb 07_prior_crossmodal_panel_results.ipynb 08_composition_and_extras.ipynb \
      09_upr_branch_hspa5.ipynb 19_braak_columns_metadata_v2.ipynb)
ja=$(ENV=deck py "$jd:$jrf" s99_pdfcheck analysis/16_figures_tables_reports/99_check_figure_pdfs.py figures)
echo "submitted; last job (PDF audit): $ja"
