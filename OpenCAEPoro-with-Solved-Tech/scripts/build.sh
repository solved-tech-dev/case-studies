#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 2 ]]; then
    echo "Usage: bash scripts/build.sh SOURCE_DIR BUILD_DIR [additional CMake options]" >&2
    exit 2
fi
src=$(cd "$1" && pwd)
build=$2
shift 2
: "${LINGLONGAMG_DIR:?Set LINGLONGAMG_DIR to the LinglongAMG SDK root}"
: "${XIANZHIKRYLOV_DIR:?Set XIANZHIKRYLOV_DIR to the XianzhiKrylov SDK root}"
options=()
if [[ -n ${CUDA_HOME:-} ]]; then
    options+=("-DCUDAToolkit_ROOT=$CUDA_HOME" "-DCMAKE_CUDA_COMPILER=$CUDA_HOME/bin/nvcc")
fi
if [[ ${OCP_CUDA_GLIBC_WORKAROUND:-0} == 1 ]]; then
    options+=("-DCMAKE_CUDA_FLAGS=-U_GNU_SOURCE -D_XOPEN_SOURCE=700 -D_DEFAULT_SOURCE --pre-include=\"$src/plugins/cpr_pressure/cuda_glibc_compat.h\"")
fi
cmake -S "$src" -B "$build" -DCMAKE_BUILD_TYPE=Release -DUSE_OPENMP=ON \
    -DUSE_FASPCPR=ON -DOCP_FASP_LINGLONGAMG_BRIDGE=ON \
    -DOCP_USE_LINGLONGAMG=ON -DUSE_XIANZHIKRYLOV=ON -DUSE_OCP_CPR_PRESSURE_PLUGIN=ON \
    "-DLINGLONGAMG_DIR=$LINGLONGAMG_DIR" "-DXianzhiKrylov_DIR=$XIANZHIKRYLOV_DIR/lib/cmake/XianzhiKrylov" \
    "-DCMAKE_CUDA_ARCHITECTURES=${CUDA_ARCHITECTURES:-80}" "${options[@]}" "$@"
cmake --build "$build" --parallel "${BUILD_JOBS:-2}" --target testOpenCAEPoro xk_cpr_pressure_provider
