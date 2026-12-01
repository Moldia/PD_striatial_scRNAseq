#!/bin/bash
#SBATCH --job-name=rev_figs
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/figures_regenerate_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/figures_regenerate_%j.err
# Redraw every revision figure with style.py (manuscript font/colours, editable PDF text), rebuild the deck and
# audit all PDFs. Only plotting/summary steps are run; heavy computations are read from results/.
set -uo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
P=~/miniconda3/envs/rapids_singlecell/bin/python
D=~/.local/share/mamba/envs/deck_rev/bin/python
for s in 03_donor_classification_robustness 05c_summarise_de 06b_external_summary 09_upr_branch_hspa5 \
         19_braak_columns 19b_xenium_sources_of_variation_v2 10_report_figures; do
  echo "=== $s $(date)"; $P scripts/$s.py > logs/figures_${s}.log 2>&1 && echo "OK $s" || { echo "FAILED $s"; tail -5 logs/figures_${s}.log; }
done
echo "=== deck"; $D analysis/16_figures_tables_reports/15_build_deck.py > logs/figures_deck.log 2>&1 && echo "OK deck" || tail -5 logs/figures_deck.log
echo "=== pdf audit"; $D analysis/16_figures_tables_reports/99_check_figure_pdfs.py figures
