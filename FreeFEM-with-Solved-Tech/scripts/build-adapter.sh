#!/usr/bin/env bash
# Build against the same FreeFEM headers, SuiteSparse and MPI ABI as the runtime.
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-cpu}
case "$mode" in cpu|gpu) ;; *) echo 'Usage: scripts/build-adapter.sh [cpu|gpu]' >&2; exit 2;; esac
: "${FREEFEM_ROOT:?set FREEFEM_ROOT to the FreeFEM install prefix}"
ffinc=${FREEFEM_INCLUDE:-$FREEFEM_ROOT/lib/ff++/4.17/include}
ssinc=${SUITESPARSE_INCLUDE:-/usr/include/suitesparse}
if [[ -n ${PETSC_DIR:-} ]]; then
    export PKG_CONFIG_PATH="$PETSC_DIR${PETSC_ARCH:+/$PETSC_ARCH}/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
fi
pkg-config --exists PETSc || { echo 'PETSc.pc not found in PKG_CONFIG_PATH' >&2; exit 2; }
read -r -a pc_cflags <<< "$(pkg-config --cflags PETSc)"
read -r -a pc_libs <<< "$(pkg-config --libs PETSc)"
mkdir -p work/build
# Keep FreeFEM C++14 headers separate from the PETSc and XianzhiKrylov translation units.
"${CXX:-g++}" -O2 -std=gnu++14 -fPIC -DBAMG_LONG_LONG -DNDEBUG -DNCHECKPTR \
    -I"$ssinc" -I"$ffinc" -c adapter/bridge.cpp -o work/build/bridge.o
"${MPICXX:-mpicxx}" -O3 -std=c++17 -shared -fPIC "${pc_cflags[@]}" \
    work/build/bridge.o adapter/solve.cpp "${pc_libs[@]}" -ldl -o work/build/ffbench.so
if [[ $mode == gpu ]]; then
    : "${XIANZHIKRYLOV_ROOT:?set XIANZHIKRYLOV_ROOT to the SDK prefix}"
    : "${CUDA_HOME:?set CUDA_HOME to the CUDA Toolkit prefix}"
    "${CXX:-g++}" -O3 -std=c++17 -shared -fPIC adapter/gpu.cpp \
        -I"$XIANZHIKRYLOV_ROOT/include" -I"$CUDA_HOME/include" \
        -L"$XIANZHIKRYLOV_ROOT/lib" -L"$CUDA_HOME/lib64" \
        -lXianzhiKrylov -lcudart -o work/build/gpu.so
fi
