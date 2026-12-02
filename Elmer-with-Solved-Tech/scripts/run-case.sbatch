#!/usr/bin/env bash
#SBATCH --job-name=elmer-xianzhikrylov
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=00:20:00
set -euo pipefail
: "${ELMER_BUNDLE:?Export ELMER_BUNDLE as the absolute package directory before submission}"
exec python3 "$ELMER_BUNDLE/scripts/run-case.py" "$@"
