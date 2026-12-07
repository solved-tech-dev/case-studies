#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
: "${PANGULU_ROOT:?Set PANGULU_ROOT to the PanguLU SDK directory}"
: "${CUDA_HOME:?Set CUDA_HOME to the CUDA toolkit directory}"
prefix=${PALACE_INSTALL_DIR:-$root/install}
palace_src=${PALACE_SRC:-$root/vendor/palace}
source_dir="$palace_src"
if [[ ! -f "$palace_src/palace/linalg/pangulu.hpp" ]]; then
    echo "Prepare the Palace source tree using the commands in README.md before building." >&2
    exit 1
fi
build_dir=${PALACE_BUILD_DIR:-$root/build}
options=(
    -DCMAKE_BUILD_TYPE=Release "-DCMAKE_INSTALL_PREFIX=$prefix"
    -DPALACE_GIT_COMMIT_ID=v0.20.0-517fb78-pangulu
    -DPALACE_WITH_PANGULU=ON -DPALACE_WITH_CUDA=OFF
    -DPALACE_WITH_SUPERLU=OFF -DPALACE_WITH_SLEPC=OFF
    -DPALACE_WITH_ARPACK=ON -DPALACE_WITH_SUNDIALS=OFF -DPALACE_WITH_GSLIB=ON
    -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON
)
if [[ -n ${PALACE_DEPS_PREFIX:-} ]]; then
    source_dir="$palace_src/palace"
    build_dir=${PALACE_BUILD_DIR:-$root/build-preinstalled}
    export PKG_CONFIG_PATH="$PALACE_DEPS_PREFIX/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
    options+=("-DCMAKE_PREFIX_PATH=$PALACE_DEPS_PREFIX"
              "-DLIBCEED_DIR=$PALACE_DEPS_PREFIX" "-DGSLIB_DIR=$PALACE_DEPS_PREFIX"
              "-DHYPRE_DIR=$PALACE_DEPS_PREFIX" "-DMETIS_DIR=$PALACE_DEPS_PREFIX"
              "-DMFEM_DIR=$PALACE_DEPS_PREFIX")
fi
cmake -S "$source_dir" -B "$build_dir" "${options[@]}" "$@"
cmake --build "$build_dir" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-4}" --target palace
if [[ -n ${PALACE_DEPS_PREFIX:-} ]]; then
    cmake --install "$build_dir"
fi
