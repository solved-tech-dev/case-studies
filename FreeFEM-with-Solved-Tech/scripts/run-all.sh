#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
backend=${1:-cpu}
if (($#)); then shift; fi
case "$backend" in cpu|gpu|both) ;; *) echo 'Usage: scripts/run-all.sh cpu|gpu|both [plates waterhead periodic insulated flux]' >&2; exit 2;; esac
if (($# == 0)); then set -- plates waterhead periodic insulated flux; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUDA_MODULE_LOADING=EAGER
: "${FREEFEM_ROOT:?set FREEFEM_ROOT to the FreeFEM install prefix}"
export FF_LOADPATH="$PWD/work/build/;$FREEFEM_ROOT/lib/ff++/4.17/lib/;${FF_LOADPATH:-}"
export LD_LIBRARY_PATH="$FREEFEM_ROOT/lib:${LD_LIBRARY_PATH:-}"
export NP=${NP:-${SLURM_NTASKS:-20}}
exec "${PYTHON:-python3}" scripts/run-case.py "$backend" "$@"
