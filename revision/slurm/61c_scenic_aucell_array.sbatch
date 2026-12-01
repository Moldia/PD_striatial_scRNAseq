#!/bin/bash
#SBATCH --job-name=61c_scenic_aucell
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/61c_scenic_aucell_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/61c_scenic_aucell_%A_%a.err
#SBATCH --array=0-2
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
LINS=(Astrocytes Microglia Oligodendroglia); L=${LINS[$SLURM_ARRAY_TASK_ID]}
export NUMBA_CACHE_DIR=${TMPDIR:-/tmp}
apptainer exec -B /lustre,/ictstr01 /lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_resources/pyscenic_0.12.1.sif python scripts/61c_scenic_consensus_aucell.py /lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_revision/$L 14
