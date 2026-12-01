#!/bin/bash
#SBATCH --job-name=rev_metav2
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/metadata_v2_rerun_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/metadata_v2_rerun_%j.err
# Re-run every analysis that reads donor metadata after switching to Human_Samples_Combined_Metadata_v2.xlsx (2026-10-14).
# DE inputs (05a) use age/sex/PMI/bank only, which are identical in v2, so 05/13 are not re-run.
set -uo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
P=~/miniconda3/envs/rapids_singlecell/bin/python
for s in 01_metadata_covariates 03_donor_classification_robustness 04_group_sensitivity_and_v1_comparison \
         08_composition_and_extras 12_covariates_explain_groups 19_braak_columns 19b_xenium_sources_of_variation_v2 \
         10_report_figures; do
  echo "=== $s $(date)"; $P scripts/$s.py || echo "FAILED $s"
done
echo "=== done $(date)"
