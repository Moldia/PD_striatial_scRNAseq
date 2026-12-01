#!/bin/bash
# Step 38 (2026-10-21): re-run every analysis that used layers['counts'] of the oligodendrocytes, on counts rebuilt from X.
#   bash slurm/38_oligo_rerun.sh <05a job id>      (05a = slurm/05a_prepare_de_inputs.sbatch, already submitted)
# Only the oligodendrocyte tasks of the array steps are re-submitted; astrocyte/microglia/OPC inputs of 05a are unchanged
# (checked by md5 against results/_superseded_2026-10-21_oligo_counts/05_de/inputs_md5.txt).
set -euo pipefail
cd "$(dirname "$0")/.."
J05A=$1
sub() { local dep=$1; shift; local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep"; sbatch --parsable $d "$@"; }
subany() { local dep=$1; shift; sbatch --parsable --dependency=afterany:$dep "$@"; }   # arrays whose R scripts may exit non-zero after writing
py() { local dep=$1 name=$2; shift 2; sub "$dep" -J "$name" slurm/run_py.sbatch "$@"; }
R=~/.local/share/mamba/envs/mast_rev/bin/Rscript
LIANA=~/miniconda3/envs/liana/bin/python

# DE on 05a inputs (oligodendrocyte tasks only)
jm=$(sub "$J05A" slurm/38b_oligo_mast_array.sbatch)
je=$(sub "$J05A" --array=12-17 slurm/05d_edger_array.sbatch)
j13a=$(sub "$J05A" --array=4,5 slurm/13a_pd_vs_control_array.sbatch)
j13d=$(sub "$J05A" --array=4,5,12,13,20,21,28,29,36,37 slurm/13d_mast_variants_array.sbatch)
j20b=$(sub "$J05A" --array=4,5 slurm/20b_amyloid_edger_array.sbatch)
j22=$(sub "$J05A" --array=2 slurm/22_amyloid_limma_array.sbatch)
j24b=$(sub "$J05A" --array=2 slurm/24b_braak_stage_array.sbatch)
j35d=$(sub "$J05A" -J s35d_thde -p cpu_p --qos=cpu_normal -t 01:00:00 -c 2 --mem=16G -o logs/38_35d_%j.out -e logs/38_35d_%j.err \
       --wrap "$R analysis/11_neuropathology_and_clinical/35d_th_de.R Oligodendrocytes results/35_th/de")
j05g=$(sub "$J05A" -J s05g_diag -p cpu_p --qos=cpu_normal -t 01:00:00 -c 2 --mem=32G -o logs/38_05g_%j.out -e logs/38_05g_%j.err \
       --wrap "$R analysis/07_differential_expression/05g_edger_diagnostics.R")
# summaries
j05f=$(subany "$jm" -J s05f_merge slurm/run_py.sbatch analysis/07_differential_expression/05f_mast_merge_chunks.py)
j05c=$(py "$j05f:$je:$j05g" s05c_desum analysis/07_differential_expression/05c_summarise_de.py)
j13b=$(py "$j13a" s13b_dilution analysis/07_differential_expression/13b_pd_vs_control_summary.py)
j13e=$(subany "$j13d:$j05f" -J s13e_fate slurm/run_py.sbatch analysis/07_differential_expression/13e_fate_original_degs_mast.py)
j20c=$(py "$j20b" s20c_amy analysis/11_neuropathology_and_clinical/20c_amyloid_summary.py)
j22b=$(sub "$j22" -J s22b_amy -c 4 slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/22b_amyloid_de_plots.py)
j23=$(sub "$j22:$je" -J s23_amyre -c 4 --mem=128G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py)
j24d=$(sub "$j24b" -J s24d_genes -c 4 --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24d_braak_stage_genes.py)
j24c=$(sub "$j24d" -J s24c_fig --mem=16G slurm/run_py.sbatch analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py)
j28=$(py "$j05f:$je" s28_fig4 analysis/07_differential_expression/28_fig4_de_programs.py)
j34=$(py "$j05f" s34_overlap analysis/07_differential_expression/34_fig2_3_deg_marker_overlap.py)
j35e=$(py "$j35d" s35e_thde analysis/11_neuropathology_and_clinical/35e_th_de_summary.py)
# cell-cell communication (all populations; oligodendrocyte expression changes)
L=""
for run in PD Control group_UPR group_Reactive group_Other; do
  j=$(sub "" -J s31a_$run slurm/run_liana.sbatch analysis/09_astrocyte_microglia_coupling/31a_liana_expanded.py $run); L="$L:$j"
done
j31b=$(sub "${L#:}" -J s31b_diff slurm/run_liana.sbatch analysis/09_astrocyte_microglia_coupling/31b_interaction_differential.py)
j31c=$(py "$j31b" s31c_fig analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py)
# MOFAcell (oligodendrocyte view)
j36a=$(sub "" -J s36a_pb -p cpu_p --qos=cpu_normal -t 01:00:00 -c 4 --mem=120G -o logs/38_36a_%j.out -e logs/38_36a_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36a_mofacell_pseudobulk.py")
j36b=$(sub "$j36a" -J s36b_mofa -p cpu_p --qos=cpu_normal -t 02:00:00 -c 8 --mem=64G -o logs/38_36b_%j.out -e logs/38_36b_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36b_mofacell_run.py && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 2000 10 7 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 3000 15 1337 && $LIANA analysis/10_multicellular_factors/36b_mofacell_run.py 5000 10 42")
j36c=$(sub "$j36b" -J s36c_mofa -p cpu_p --qos=cpu_normal -t 01:00:00 -c 4 --mem=48G -o logs/38_36c_%j.out -e logs/38_36c_%j.err --wrap "$LIANA analysis/10_multicellular_factors/36c_mofacell_analysis.py")
j36d=$(py "$j36c" s36d_mofa analysis/10_multicellular_factors/36d_mofacell_figure.py)
ALL="$j05c:$j13b:$j13e:$j20c:$j22b:$j23:$j24c:$j28:$j34:$j35e:$j31c:$j36d"
echo "05f=$j05f 05c=$j05c 13e=$j13e 28=$j28 31c=$j31c 36d=$j36d"
echo "ALL=$ALL"
