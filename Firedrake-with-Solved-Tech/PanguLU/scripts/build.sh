#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${PANGULU_ROOT:?Set PANGULU_ROOT to your installed SDK}"
: "${CUDA_HOME:=/usr/local/cuda}"
mkdir -p build
"${CXX:-g++}" -std=c++17 -O2 -fopenmp adapter/pangulu_solver.cpp \
  -I"$PANGULU_ROOT/include" -I"${CUDA_INCLUDE:-$CUDA_HOME/include}" \
  -L"$PANGULU_ROOT/lib" -L"$PANGULU_ROOT/lib64" -L"${CUDA_LIB:-$CUDA_HOME/lib64}" \
  -lpangulu -l:libcudart.so.12 -o build/pangulu_solve
