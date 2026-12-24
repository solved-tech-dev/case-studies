#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${PANGULU_ROOT:?Set PANGULU_ROOT to the PanguLU SDK directory}"
export CUDA_HOME=${CUDA_HOME:-/usr/local/cuda}
jobs=${JOBS:-4}
scripts/prepare.sh
if [[ -z "${Chrono_DIR:-}" ]]; then
    args=()
    if [[ -n "${EIGEN3_INCLUDE_DIR:-}" ]]; then
        args+=("-DEIGEN3_INCLUDE_DIR=$EIGEN3_INCLUDE_DIR")
    fi
    cmake -S build/chrono -B build/core -DCH_USE_SIMD=OFF -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG" -DBUILD_DEMOS=OFF -DBUILD_TESTING=OFF \
        -DBUILD_BENCHMARKING=OFF "${args[@]}"
    # ChronoConfig checks for both default libraries, even when we only link the core.
    cmake --build build/core --target ChronoModels_robot -j "$jobs"
    Chrono_DIR="$PWD/build/core/cmake"
fi
cmake -S . -B build/app -DChrono_DIR="$Chrono_DIR" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG"
cmake --build build/app -j "$jobs"
