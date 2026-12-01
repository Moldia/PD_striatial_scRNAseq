#!/bin/bash
#SBATCH --job-name=rev06a_ext
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=220G
#SBATCH --time=23:00:00
#SBATCH --array=0-6
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/06a_external_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/06a_external_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(xu2023_putamen zhu2024_pfc wang2024_sn smajic2022_midbrain kamath2022_sn martirosyan2024_sn fullard2024_multiregion)
~/miniconda3/envs/rapids_singlecell/bin/python analysis/13_multiregion_and_external_cohorts/06a_external_build_and_score.py ${DS[$SLURM_ARRAY_TASK_ID]}
