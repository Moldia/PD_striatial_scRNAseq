#!/bin/bash
# Step 38, stage 2 (2026-10-21, approved by Sergio): astrocyte and EpC counts rebuilt from X as well
# (common.COUNTS_FROM_X_POPULATIONS). Re-runs the astrocyte tasks of the DE arrays, every reader of astrocyte/EpC counts,
# and all summaries downstream of either the oligodendrocyte (stage 1, slurm/38_oligo_rerun.sh) or astrocyte re-runs.
#   bash slurm/38_astro_rerun.sh <colon-separated job ids of still-running stage-1 arrays>
set -euo pipefail
cd "$(dirname "$0")/.."
WAIT1=$1
sub() { local dep=$1; shift; local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep"; sbatch --parsable $d "$@"; }
subany() { local dep=$1; shift; sbatch --parsable --dependency=afterany:$dep "$@"; }
py() { local dep=$1 name=$2 mem=$3; shift 3; sub "$dep" -J "$name" --mem=$mem slurm/run_py.sbatch "$@"; }
R=~/.local/share/mamba/envs/mast_rev/bin/Rscript
LIANA=~/miniconda3/envs/liana/bin/python
W="-p cpu_p --qos=cpu_normal"

# inputs: astrocyte DE inputs (05a, astrocytes only; other cell types untouched), per-cell QC columns (02)
j05a=$(sub "" -J s05a_astro --mem=160G -c 4 -t 04:00:00 slurm/run_py.sbatch analysis/07_differential_expression/05a_prepare_de_inputs.py Astrocytes)
j02=$(sub "" slurm/02_cell_module_scores.sbatch)
j12=$(sub "$j02" slurm/12_covariates_explain_groups.sbatch)
# astrocyte DE tasks
jm=$(sub "$j05a" --export=ALL,CT=Astrocytes slurm/38b_oligo_mast_array.sbatch)
je=$(sub "$j05a" --array=0-5 slurm/05d_edger_array.sbatch)
j13a=$(sub "$j05a" --array=0,1 slurm/13a_pd_vs_control_array.sbatch)
j13c=$(sub "$j05a" --array=0,1 slurm/13c_mast_fast_array.sbatch)
j13d=$(sub "$j05a" --array=0,1,8,9,16,17,24,25,32,33 slurm/13d_mast_variants_array.sbatch)
j20b=$(sub "$j05a" --array=0,1 slurm/20b_amyloid_edger_array.sbatch)
j22=$(sub "$j05a" --array=0 slurm/22_amyloid_limma_array.sbatch)
j24b=$(sub "$j05a" --array=0 slurm/24b_braak_stage_array.sbatch)
j35d=$(sub "$j05a" -J s35d_thde $W -t 01:00:00 -c 2 --mem=16G -o logs/38_35d_%j.out -e logs/38_35d_%j.err \
       --wrap "$R analysis/11_neuropathology_and_clinical/35d_th_de.R Astrocytes results/35_th/de")
j05g=$(sub "$j05a" -J s05g_diag $W -t 01:00:00 -c 2 --mem=32G -o logs/38_05g_%j.out -e logs/38_05g_%j.err --wrap "$R analysis/07_differential_expression/05g_edger_diagnostics.R")
# summaries (oligodendrocyte + astrocyte); MAST arrays may end FAILED on single tasks -> afterany, checked by 05f
j05f=$(subany "$jm:$WAIT1" -J s05f_merge slurm/run_py.sbatch analysis/07_differential_expression/05f_mast_merge_chunks.py)
j05c=$(py "$j05f:$je:$j05g" s05c_desum 64G analysis/07_differential_expression/05c_summarise_de.py)
j13b=$(py "$j13a:$j13c" s13b_dilution 64G analysis/07_differential_expression/13b_pd_vs_control_summary.py)
j13e=$(subany "$j13d:$j05f:$WAIT1" -J s13e_fate slurm/run_py.sbatch analysis/07_differential_expression/13e_fate_original_degs_mast.py)
j20c=$(py "$j20b" s20c_amy 64G analysis/11_neuropathology_and_clinical/20c_amyloid_summary.py)
j22b=$(sub "$j22" -J s22b_amy -c 4 slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/22b_amyloid_de_plots.py)
j23=$(sub "$j22:$je" -J s23_amyre -c 4 --mem=128G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py)
j24d=$(sub "$j24b" -J s24d_genes -c 4 --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24d_braak_stage_genes.py)
j24c=$(sub "$j24d" -J s24c_fig --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py)
j28=$(py "$j05f:$je" s28_fig4 64G analysis/07_differential_expression/28_fig4_de_programs.py)
j34=$(py "$j05f" s34_overlap 64G analysis/07_differential_expression/34_fig2_3_deg_marker_overlap.py)
j35=$(py "$j34:$j05f" s35_fig23 96G analysis/07_differential_expression/35_fig2_3_manuscript_panels.py)
j35e=$(py "$j35d" s35e_thde 64G analysis/11_neuropathology_and_clinical/35e_th_de_summary.py)
# alternative reactivity gene sets (from astrocyte MAST_RE and AR2 markers of step 23) -> scoring in all datasets
j35a=$(py "$j05f:$j23" s35a_gs 32G analysis/08_pathways_and_regulons/35a_reactivity_genesets.py)
j35b=$(sub "$j35a" slurm/35b_genesets_array.sbatch)
j35c=$(py "$j35b" s35c_alt 64G analysis/08_pathways_and_regulons/35c_alt_reactivity_analysis.py)
j35dalt=$(py "$j35c" s35d_altfig 32G analysis/08_pathways_and_regulons/35d_alt_reactivity_figures.py)
# module consistency in this study (task 0) -> nulls -> scorecard
j16=$(sub "" --array=0 slurm/16_module_consistency_array.sbatch)
j16b=$(sub "$j16" --array=0 slurm/16b_random_nulls_array.sbatch)
j17=$(py "$j16b" s17_score 32G analysis/13_multiregion_and_external_cohorts/17_reproducibility_scorecard.py)
j36p=$(py "$j16:$j23" s36_pmiage 32G analysis/02_donor_metadata/36_pmi_age_check.py)
j37=$(py "$j16:$j23" s37_perds 32G analysis/13_multiregion_and_external_cohorts/37_per_dataset_reactive_plots.py)
# astrocyte / microglia ranked lists
j30a=$(py "" s30a 96G analysis/09_astrocyte_microglia_coupling/30a_state_rank_lists.py)
j30b=$(py "$j30a:$j05f" s30b 48G analysis/09_astrocyte_microglia_coupling/30b_astro_microglia_correspondence.py)
j30c=$(py "$j30b" s30c 32G analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py)
# cell-cell communication
L=""
for run in PD Control group_UPR group_Reactive group_Other; do
  j=$(sub "" -J s31a_$run slurm/run_liana.sbatch analysis/09_astrocyte_microglia_coupling/31a_liana_expanded.py $run); L="$L:$j"
done
j31b=$(sub "${L#:}" -J s31b_diff slurm/run_liana.sbatch analysis/09_astrocyte_microglia_coupling/31b_interaction_differential.py)
j31c=$(py "$j31b" s31c_fig 32G analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py)
j33b=$(py "$j31b:$j30a" s33b_edt 32G analysis/16_figures_tables_reports/33b_new_extended_data_tables.py)
# MOFAcell
j36a=$(sub "" -J s36a_pb $W -t 01:00:00 -c 4 --mem=120G -o logs/38_36a_%j.out -e logs/38_36a_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36a_mofacell_pseudobulk.py")
j36b=$(sub "$j36a" -J s36b_mofa $W -t 02:00:00 -c 8 --mem=64G -o logs/38_36b_%j.out -e logs/38_36b_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36b_mofacell_run.py && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 2000 10 7 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 3000 15 1337 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 5000 10 42")
j36c=$(sub "$j36b" -J s36c_mofa $W -t 01:00:00 -c 4 --mem=48G -o logs/38_36c_%j.out -e logs/38_36c_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36c_mofacell_analysis.py")
j36d=$(py "$j36c" s36d_mofa 32G analysis/10_multicellular_factors/36d_mofacell_figure.py)
ALL="$j12:$j05c:$j13b:$j13e:$j20c:$j22b:$j23:$j24c:$j28:$j35:$j35e:$j35dalt:$j17:$j36p:$j37:$j30c:$j31c:$j33b:$j36d"
echo "05a=$j05a mast=$jm 05f=$j05f"
echo "ALL=$ALL"
