#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-all}
if (( $# > 0 ));then shift;fi
case $mode in all|goma|solver) ;; *) echo "Usage: $0 [all|goma|solver] [extra CMake flags]" >&2;exit 2;;esac
mkdir -p build
if [[ $mode != solver ]];then
  for rev in ${GOMA_REVISIONS:-90474e77 709cfe59}; do
    scripts/prepare-source.sh "$rev"
    opt=-O1; vars=18
    if [[ $rev == 90474e77 ]];then opt=-O3; vars=15;fi
    cmake -S "build/goma-src-$rev" -B "build/goma-$rev" -DCMAKE_BUILD_TYPE=Release \
      -DENABLE_PETSC=OFF -DENABLE_MUMPS=OFF -DENABLE_UMFPACK=ON \
      -DENABLE_TESTING=OFF -DENABLE_ARPACK=OFF -DENABLE_OMEGA_H=OFF \
      -DMAX_PROB_VAR="$vars" -DMAX_CONC=4 -DMDE=27 -DMAX_NUMBER_MATLS=9 \
      -DCMAKE_C_FLAGS_RELEASE="$opt -DNDEBUG" -DCMAKE_CXX_FLAGS_RELEASE="$opt -DNDEBUG" "$@"
    cmake --build "build/goma-$rev" --target goma_exe -j "${JOBS:-4}"
  done
fi
if [[ $mode != goma ]];then
  : "${PANGULU_ROOT:?Set PANGULU_ROOT to the PanguLU SDK}"
  cuda_inc=${CUDA_INCLUDE:-${CUDA_HOME:-/usr/local/cuda}/include}
  cuda_lib=${CUDA_LIB:-${CUDA_HOME:-/usr/local/cuda}/lib64}
  "${CXX:-g++}" -O3 -std=c++17 -fopenmp -I"$PANGULU_ROOT/include" -I"$cuda_inc" \
    adapter/pangulu_solver.cc -L"$PANGULU_ROOT/lib" -L"$cuda_lib" \
    -lpangulu -l:libcudart.so.12 -Wl,-rpath,"$PANGULU_ROOT/lib:$cuda_lib" -o build/pangulu_solver
fi
