#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${CUDA_HOME:?Set CUDA_HOME to the CUDA Toolkit root}"
: "${LINGLONGAMG_ROOT:?Set LINGLONGAMG_ROOT to the LinglongAMG SDK root}"
: "${XIANZHIKRYLOV_ROOT:?Set XIANZHIKRYLOV_ROOT to the XianzhiKrylov SDK root}"
mkdir -p work/build
"${CXX:-g++}" -std=c++20 -O3 -shared -fPIC adapter/gpu.cpp \
    -I"$CUDA_HOME/include" -I"$XIANZHIKRYLOV_ROOT/include" \
    -I"$LINGLONGAMG_ROOT/include" -I"$LINGLONGAMG_ROOT/lib" \
    -L"$CUDA_HOME/lib64" -L"$LINGLONGAMG_ROOT/lib" -L"$XIANZHIKRYLOV_ROOT/lib" \
    -llinglongamg -lXianzhiKrylov -lcudart -o work/build/gpu.so
printf 'Built %s\n' "$PWD/work/build/gpu.so"
