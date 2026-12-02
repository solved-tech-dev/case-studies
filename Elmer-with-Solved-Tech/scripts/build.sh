#!/usr/bin/env bash
set -euo pipefail
package_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
source_dir=${ELMER_SOURCE_DIR:-$package_dir/work/source}
build_dir=${ELMER_BUILD_DIR:-$package_dir/work/build}
install_dir=${ELMER_HOME:-$package_dir/work/install}
: "${XIANZHIKRYLOV_ROOT:?Set XIANZHIKRYLOV_ROOT to the XianzhiKrylov 26.48 SDK root}"
: "${CUDA_HOME:?Set CUDA_HOME to the CUDA toolkit root}"
[[ -f $source_dir/fem/src/ElmerCampaignObserve.cpp ]] || { echo 'Run prepare-source.py first.' >&2; exit 1; }
[[ -f $XIANZHIKRYLOV_ROOT/include/XianzhiKrylovAPI.h ]] || { echo 'Missing SDK include/XianzhiKrylovAPI.h.' >&2; exit 1; }
[[ -f $XIANZHIKRYLOV_ROOT/lib/libXianzhiKrylov.so ]] || { echo 'Missing SDK lib/libXianzhiKrylov.so.' >&2; exit 1; }
cmake_command=${CMAKE:-cmake}
options=(
  -DCMAKE_BUILD_TYPE=Release
  "-DCMAKE_C_COMPILER=${CC:-mpicc}" "-DCMAKE_CXX_COMPILER=${CXX:-mpicxx}"
  "-DCMAKE_Fortran_COMPILER=${FC:-mpifort}" "-DCMAKE_INSTALL_PREFIX=$install_dir"
  '-DCMAKE_Fortran_FLAGS_RELEASE=-O3 -DNDEBUG'
  -DWITH_MPI=ON -DWITH_OpenMP=ON -DBUILD_TESTING=OFF
  -DWITH_ElmerIce=OFF -DWITH_ELMERGUI=OFF -DWITH_ELMERPOST=OFF -DWITH_CONTRIB=OFF
  -DWITH_Mumps=OFF -DWITH_UMFPACK=ON -DWITH_Hypre=OFF
  '-DINCLUDE_ELMER_MODULES=StatElecSolve;ElectricForce;FlowSolve;StructuredMeshMapper;SaveMesh;SaveData;ResultOutputSolve'
  -DWITH_XianzhiKrylov=ON "-DXianzhiKrylov_ROOT=$XIANZHIKRYLOV_ROOT"
  -DWITH_LinglongAMG=OFF "-DCUDAToolkit_ROOT=$CUDA_HOME"
  -DELMER_FEM_REVISION=7a29c62+solved-tech -DRESET_ELMER_REVISION=OFF
  -DELMER_FEM_BRANCH=elmer-xianzhikrylov -DRESET_ELMER_BRANCH=OFF
)
if [[ -n ${OPENBLAS_ROOT:-} ]]; then options+=("-DCMAKE_PREFIX_PATH=$OPENBLAS_ROOT" -DBLA_VENDOR=OpenBLAS); fi
if [[ -n ${OPENSSL_ROOT_DIR:-} ]]; then options+=("-DOPENSSL_ROOT_DIR=$OPENSSL_ROOT_DIR"); fi
if [[ -n ${LINGLONGAMG_ROOT:-} ]]; then options+=(-DWITH_LinglongAMG=ON "-DLinglongAMG_ROOT=$LINGLONGAMG_ROOT"); fi
"$cmake_command" -S "$source_dir" -B "$build_dir" "${options[@]}" "$@"
"$cmake_command" --build "$build_dir" --parallel "${BUILD_JOBS:-4}"
"$cmake_command" --install "$build_dir"
