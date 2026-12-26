#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
scripts/prepare.sh
export CUDA_HOME=${CUDA_HOME:-/usr/local/cuda}
cmake -S . -B build/app -DCMAKE_BUILD_TYPE=Release -DWITH_PANGULU="${WITH_PANGULU:-ON}"
cmake --build build/app --parallel "${JOBS:-4}"
