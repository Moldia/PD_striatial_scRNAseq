#!/bin/bash
#SBATCH --job-name=rev16c_uniq
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=04:00:00
#SBATCH --array=0-7
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/16c_uniq_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/16c_uniq_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(this_study_striatum fullard2024_multiregion xu2023_putamen kamath2022_sn smajic2022_midbrain wang2024_sn martirosyan2024_sn zhu2024_pfc)
~/miniconda3/envs/rapids_singlecell/bin/python analysis/13_multiregion_and_external_cohorts/16c_coupling_without_shared_genes.py ${DS[$SLURM_ARRAY_TASK_ID]}
