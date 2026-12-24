#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
output=${1:-runs/demo}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-40}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
mkdir -p "$(dirname "$output")"
mkdir "$output"
for model in shell wheel crank; do
    build/app/chrono_pangulu "$model" "$output/$model.bin" | tee "$output/$model.log"
    grep -qx PASS "$output/$model.log"
done
