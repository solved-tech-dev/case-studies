#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-}" in
    elastic|heat|poisson) model=$1 ;;
    *) echo "Usage: $0 elastic|heat|poisson [new-output-directory]" >&2; exit 2 ;;
esac
target=${2:-runs/$model}
mkdir -p "$(dirname "$target")"
mkdir "$target"
out=$(cd "$target" && pwd)
bin=$PWD/build/app
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-40}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
cp cases/"$model"/*.mesh "$out/"
cd "$out"
"$bin/$model" assemble system.bin | tee assembly.log
"$bin/pangulu_solve" system.bin solution.bin | tee solver.log
"$bin/$model" field solution.bin field.vtk | tee field.log
echo "Completed $model. Results in $out"
