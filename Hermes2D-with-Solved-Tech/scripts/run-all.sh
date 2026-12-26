#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-runs/all}
mkdir -p "$(dirname "$out")"
mkdir "$out"
for model in elastic heat poisson; do
    scripts/run-case.sh "$model" "$out/$model"
done
