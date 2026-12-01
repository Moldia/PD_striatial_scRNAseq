#!/bin/bash
#SBATCH --job-name=rev32d_mast
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=23:00:00
#SBATCH --array=0-29%10
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/32d_mast_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/32d_mast_%A_%a.err
# 5 cell types x 2 regions x 3 comparisons = 30 tasks (MAST fixed, then donor x region random effect; same script as 05b)
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
CTS=(Vascular Endothelial Pericytes Fibroblasts PM); REG=(Putamen Caudate); CMP=(PD_vs_Control UPR_vs_Other Reactive_vs_Other)
i=$SLURM_ARRAY_TASK_ID; ct=${CTS[$((i/6))]}; rg=${REG[$(((i/3)%2))]}; cp=${CMP[$((i%3))]}
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/05b_mast_edger.R results/32_vascular_immune/mast_inputs/${ct}_${rg} $cp results/32_vascular_immune/mast_out $SLURM_CPUS_PER_TASK
