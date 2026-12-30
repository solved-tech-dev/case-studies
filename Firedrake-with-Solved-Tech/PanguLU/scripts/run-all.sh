#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-runs/all}
mkdir -p "$(dirname "$out")"
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1
export PANGULU_THREADS=${PANGULU_THREADS:-40}
for c in torsion cantilever elastic2d; do
    OMP_NUM_THREADS=1 "${PYTHON:-python3}" -u run.py "$c" "$out/$c" | tee "$out/$c.log"
done
