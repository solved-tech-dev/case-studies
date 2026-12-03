#!/usr/bin/env bash
set -euo pipefail
if [[ $# -gt 1 || ${1:-pangulu} != pangulu ]]; then
    echo "Usage: $0 [pangulu]" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
: "${PANGULU_ROOT:?Set PANGULU_ROOT to your SDK directory}"
cuda=${CUDA_HOME:-/usr/local/cuda}
out="$root/build/adapter"
mkdir -p "$out"
"${CXX:-g++}" -std=c++17 -O2 -fPIC -shared -fopenmp \
    -I"$PANGULU_ROOT/include" -I"${CUDA_INCLUDE:-$cuda/include}" -I"${CUDA_NVCC_INCLUDE:-$cuda/include}" \
    "$root/adapter/bridge.cpp" -L"${CUDA_LIB:-$cuda/lib64}" -l:libcudart.so.12 \
    -L"$PANGULU_ROOT/lib" -Wl,--no-as-needed -lpangulu -lpangulu_platform -o "$out/pangulu.so"
