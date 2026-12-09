#!/usr/bin/env bash
set -euo pipefail
kratos_bundle=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${KRATOS_SOURCE_DIR:?Set KRATOS_SOURCE_DIR to the Kratos source tree}"
: "${KRATOS_BUILD_DIR:?Set KRATOS_BUILD_DIR to its CMake build directory}"
: "${KRATOS_INSTALL_DIR:?Set KRATOS_INSTALL_DIR to its Python/library install directory}"
: "${BOOST_ROOT:?Set BOOST_ROOT to the Boost installation prefix}"
: "${EIGEN_ROOT:?Set EIGEN_ROOT to the directory containing Eigen/Core}"
: "${CUDA_HOME:?Set CUDA_HOME to the CUDA Toolkit prefix}"
: "${LINGLONGAMG_ROOT:?Set LINGLONGAMG_ROOT to the LinglongAMG SDK prefix}"
kratos_python=${PYTHON:-python3}
kratos_cxx=${CXX:-c++}
kratos_output=${KRATOS_ADAPTER_BUILD_DIR:-"$kratos_bundle/work/build"}
kratos_suffix=$("$kratos_python" -c 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX"))')
kratos_python_include=$("$kratos_python" -c 'import sysconfig; print(sysconfig.get_paths()["include"])')
test -f "$KRATOS_SOURCE_DIR/kratos/includes/model_part.h"
test -d "$KRATOS_BUILD_DIR/kratos"
test -f "$KRATOS_INSTALL_DIR/libs/libKratosCore.so"
test -f "$BOOST_ROOT/include/boost/property_tree/json_parser.hpp"
test -f "$EIGEN_ROOT/Eigen/Core"
test -f "$CUDA_HOME/include/cuda_runtime_api.h"
test -f "$LINGLONGAMG_ROOT/include/linglongamg.h"
mkdir -p "$kratos_output"
"$kratos_cxx" -std=c++20 -O3 -funroll-loops -fPIC -shared -fopenmp \
  -DBOOST_UBLAS_MOVE_SEMANTICS -DEIGEN_MPL2_ONLY -DKRATOS_SMP_OPENMP -DKRATOS_PYTHON \
  -I"$KRATOS_SOURCE_DIR/kratos" -I"$KRATOS_BUILD_DIR/kratos" \
  -isystem "$KRATOS_SOURCE_DIR/external_libraries" -I"$kratos_python_include" \
  -isystem "$BOOST_ROOT/include" -isystem "$EIGEN_ROOT" \
  -I"$CUDA_HOME/include" -I"$LINGLONGAMG_ROOT/include" \
  "$kratos_bundle/adapter/solver_bench.cpp" \
  -L"$KRATOS_INSTALL_DIR/libs" -lKratosCore -L"$CUDA_HOME/lib64" -lcudart -ldl \
  -Wl,-rpath,"$KRATOS_INSTALL_DIR/libs" -Wl,-rpath,"$CUDA_HOME/lib64" \
  -o "$kratos_output/_kratos_solver_bench$kratos_suffix.tmp"
mv "$kratos_output/_kratos_solver_bench$kratos_suffix.tmp" "$kratos_output/_kratos_solver_bench$kratos_suffix"
printf '%s\n' "$kratos_output/_kratos_solver_bench$kratos_suffix"
