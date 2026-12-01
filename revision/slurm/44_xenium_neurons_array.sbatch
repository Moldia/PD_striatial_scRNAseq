#!/bin/bash
#SBATCH --job-name=rev44_neur
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --array=0-4
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/44_neurons_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/44_neurons_%A_%a.err
# R3 major 1: per-replicate tables/pseudobulks (0), GloScope on all cells / without neurons / neurons only (1-3),
# per-neuron neighbourhood + counts (4)
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
MODE=(tables gloscope_all gloscope_no_neurons gloscope_neurons neighbours)
~/miniconda3/envs/rapids_singlecell/bin/python scripts/44a_xenium_neurons_prepare.py ${MODE[$SLURM_ARRAY_TASK_ID]}
