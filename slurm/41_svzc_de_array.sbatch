#!/bin/bash
#SBATCH --job-name=rev41_svzc
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --array=0-2
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/41_svzc_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/41_svzc_%A_%a.err
# R2 minor 2: MAST (fixed + unit RE) and edgeR pseudobulk within caudate SVZCs; inputs from 41a_svzc_prepare.py
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
CMP=(PD_vs_Control UPR_vs_Other Reactive_vs_Other)
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/05b_mast_edger.R results/41_svzc/inputs/SVZCs_Caudate ${CMP[$SLURM_ARRAY_TASK_ID]} results/41_svzc/de $SLURM_CPUS_PER_TASK || true   # MAST files are written before the edgeR block fails
# 05b's edgeR block cannot read the gzipped pseudobulk (no R.utils; it exits after writing the MAST files): edgeR via 05d
$E/bin/Rscript analysis/07_differential_expression/05d_edger_pseudobulk.R results/41_svzc/inputs/SVZCs_Caudate ${CMP[$SLURM_ARRAY_TASK_ID]} results/41_svzc/de
