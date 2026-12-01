#!/usr/bin/env bash
# Build one JOREK executable with the PanguLU adapter for a published case.
# Usage: tools/build-jorek.sh <pellet|aug_spi|rmp|tear>
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
case=${1:?Usage: build-jorek.sh <pellet|aug_spi|rmp|tear>}
meta="$root/cases/$case/case.json"
[ -f "$meta" ] || { echo "Unknown case: $case" >&2; exit 1; }
: "${JOREK_SRC:?Set JOREK_SRC to the patched JOREK checkout}"
: "${JOREK_MAKEFILE_INC:?Set JOREK_MAKEFILE_INC to a working Makefile.inc with MPI, MUMPS, HDF5 and FFTW}"
: "${PANGULU_ROOT:?Set PANGULU_ROOT to the directory containing include and lib}"
cuda=${CUDA_ROOT:-${CUDA_HOME:-/usr/local/cuda}}
model=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["model"])' "$meta")
config=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["config"])' "$meta")

# Set BUILD_WORK to a fast local disk on clusters with network home directories.
out="$root/_work/build"
work=${BUILD_WORK:-$out}
src="$work/src-$case"
mkdir -p "$out" "$work"
rm -rf "$src"
# One source copy per case: util/config.sh edits the model settings in place.
mkdir -p "$src"
tar -C "$JOREK_SRC" --exclude=.git -cf - . | tar -C "$src" -xf -
cp "$root/adapter/mod_pangulu.f90" "$root/adapter/pangulu_bridge.c" "$root/adapter/pangulu_bridge.h" "$src/solvers/"
cp "$JOREK_MAKEFILE_INC" "$src/Makefile.inc"
cat >> "$src/Makefile.inc" <<EOF

# Added by JOREK-with-Solved-Tech: the equilibrium solve stays on MUMPS, time steps use PanguLU.
USE_MUMPS = 1
USE_PANGULU = 1
PANGULU_ROOT = $PANGULU_ROOT
CUDA_ROOT = $cuda
EOF
cd "$src"
# shellcheck disable=SC2086
./util/config.sh $config
make -j"${BUILD_JOBS:-4}" > make.log 2>&1 || { tail -30 make.log >&2; exit 1; }
cp "jorek_model$model" "$out/jorek_$case"
echo "Built $out/jorek_$case"
