#!/bin/bash
#SBATCH --job-name=61b_scenic_grn
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=180G
#SBATCH --time=23:59:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/61b_scenic_grn_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/61b_scenic_grn_%A_%a.err
#SBATCH --array=0-8
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
LINS=(Astrocytes Microglia Oligodendroglia); L=${LINS[$((SLURM_ARRAY_TASK_ID / 3))]}; S=$((SLURM_ARRAY_TASK_ID % 3))
export OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=${TMPDIR:-/tmp}
apptainer exec -B /lustre,/ictstr01 /lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_resources/pyscenic_0.12.1.sif python analysis/08_pathways_and_regulons/61b_scenic_grn_ctx.py /lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_revision/$L $S 30
