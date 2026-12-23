#!/usr/bin/env bash
# Launch a fresh MPI world for each problem.
set -euo pipefail
cd "$(dirname "$0")/.."
backend=${1:-cpu}
if (($#)); then shift; fi
if [[ "$backend" != cpu && "$backend" != gpu ]]; then
    echo 'Usage: scripts/run-all.sh cpu|gpu [cube box periodic nonlinear]' >&2
    exit 2
fi
if (($# == 0)); then set -- cube box periodic nonlinear; fi
ranks=${NP:-${SLURM_NTASKS:-20}}
read -r -a flags <<< "${MPIEXEC_FLAGS:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for name in "$@"; do
    "${MPIEXEC:-mpiexec}" "${flags[@]}" -n "$ranks" "${PYTHON:-python3}" \
        scripts/run-case.py "$name" "$backend" --output "${OUTPUT_DIR:-work/results}"
done
