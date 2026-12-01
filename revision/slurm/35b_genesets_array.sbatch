#!/bin/bash
#SBATCH --job-name=rev35b
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --array=0-8
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/35b_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/35b_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
DS=(this_study_striatum fullard2024_multiregion menon2026 xu2023_putamen kamath2022_sn smajic2022_midbrain wang2024_sn martirosyan2024_sn zhu2024_pfc)
~/miniconda3/envs/rapids_singlecell/bin/python scripts/35b_score_genesets.py ${DS[$SLURM_ARRAY_TASK_ID]}
