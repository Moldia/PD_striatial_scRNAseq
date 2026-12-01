#!/bin/bash
#SBATCH --job-name=rev38b_mast
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=23:59:00
#SBATCH --array=0-77
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/38b_olmast_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/38b_olmast_%A_%a.err
# MAST re-run on counts rebuilt from X (step 38) for one cell type (env CT, default Oligodendrocytes):
# 2 regions x 3 comparisons x (12 MAST_RE gene chunks + 1 MAST_fixed) = 78 tasks, all through 05e (same models as 05b;
# chunks merged by 05f). Usage: sbatch [--export=ALL,CT=Astrocytes] slurm/38b_oligo_mast_array.sbatch
set -euo pipefail
CT=${CT:-Oligodendrocytes}
export TMPDIR=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/scratch/tmp_r/${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}; mkdir -p $TMPDIR   # node /tmp full on some nodes (R_TempDir)
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
REG=(Putamen Caudate); CMP=(PD_vs_Control UPR_vs_Other Reactive_vs_Other); N=12
i=$SLURM_ARRAY_TASK_ID; k=$((i/13)); j=$((i%13)); rg=${REG[$((k/3))]}; cp=${CMP[$((k%3))]}
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
if [ $j -lt $N ]; then
  $E/bin/Rscript analysis/07_differential_expression/05e_mast_chunk.R results/05_de/inputs/${CT}_$rg $cp results/05_de/out $SLURM_CPUS_PER_TASK re $j $N
else
  $E/bin/Rscript analysis/07_differential_expression/05e_mast_chunk.R results/05_de/inputs/${CT}_$rg $cp results/05_de/out $SLURM_CPUS_PER_TASK fixed
fi
