#!/usr/bin/env bash
# Point the hard-coded absolute paths of the code to your machine (run once after cloning; review with `git diff`).
#   bash tools/relocate_paths.sh --project "$PWD" --data /path/to/data \
#        [--python /path/env/bin/python] [--rscript /path/env/bin/Rscript] [--deck-python ...] [--liana-python ...]
# --project : folder that plays the role of the original project root (normally this repository's root)
# --data    : folder with the data objects (docs/DATA_AND_PATHS.md)
set -euo pipefail
OLD_PROJECT=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
OLD_DATA=/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas
OLD_PY='~/miniconda3/envs/rapids_singlecell/bin/python'
OLD_PY_ABS=/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python
OLD_R='~/.local/share/mamba/envs/mast_rev/bin/Rscript'
OLD_DECK='~/.local/share/mamba/envs/deck_rev/bin/python'
OLD_LIANA='~/miniconda3/envs/liana/bin/python'
PROJECT= DATA= PY= R= DECK= LIANA=
while [[ $# -gt 0 ]]; do case $1 in
  --project) PROJECT=$2; shift 2;; --data) DATA=$2; shift 2;; --python) PY=$2; shift 2;;
  --rscript) R=$2; shift 2;; --deck-python) DECK=$2; shift 2;; --liana-python) LIANA=$2; shift 2;;
  *) echo "unknown option $1"; exit 1;; esac; done
ROOT=$(cd "$(dirname "$0")/.." && pwd)
mapfile -t FILES < <(cd "$ROOT" && git ls-files '*.py' '*.R' '*.sh' '*.sbatch' '*.ipynb' | grep -v '^tools/')
rep() { [[ -z "$2" ]] && return; echo "replace $1 -> $2"; (cd "$ROOT" && printf '%s\0' "${FILES[@]}" | xargs -0 sed -i "s#$1#$2#g"); }
rep "$OLD_PROJECT" "$PROJECT"
rep "$OLD_DATA" "$DATA"
rep "$OLD_PY_ABS" "$PY"
rep "$OLD_PY" "$PY"
rep "$OLD_R" "$R"
rep "$OLD_DECK" "$DECK"
rep "$OLD_LIANA" "$LIANA"
echo "done; SLURM headers (partition, qos, memory, log paths) still need manual edits."
