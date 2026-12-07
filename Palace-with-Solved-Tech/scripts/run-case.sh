#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
if (( $# < 1 || $# > 2 )); then
    echo "Usage: $0 {cavity2d-driven|coaxial-matched|cavity2d-transient} [input|fields]" >&2
    exit 2
fi
case "$1" in
    cavity2d-driven|coaxial-matched|cavity2d-transient) name=$1 ;;
    *) echo "Unknown case: $1" >&2; exit 2 ;;
esac
case "${2:-input}" in
    input|fields) mode=${2:-input} ;;
    *) echo "Choose input or fields" >&2; exit 2 ;;
esac
prefix=${PALACE_INSTALL_DIR:-$root/install}
bin=${PALACE_BIN:-$prefix/bin/palace-x86_64.bin}
bin=$(realpath "$bin")
[[ -x "$bin" ]] || { echo "Missing Palace executable: $bin" >&2; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-40}
export OMP_DYNAMIC=${OMP_DYNAMIC:-FALSE}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
work_root=${PALACE_RUN_DIR:-$root/runs}
mkdir -p "$work_root"
work=$(mktemp -d "$work_root/$name-$mode.XXXXXX")
cd "$work"
cp "$root/cases/$name/$mode.json" input.json
ln -s "$root/cases/$name/mesh" mesh
printf 'Run directory: %s\n' "$PWD"
"$bin" input.json 2>&1 | tee run.log
