#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
: "${PANGULU_ROOT:?Set PANGULU_ROOT to your CUDA 12.9 PanguLU 26.49 SDK}"
cmake -S "$root" -B "$root/build" -DCMAKE_BUILD_TYPE=Release -DPANGULU_ROOT="$PANGULU_ROOT" "$@"
cmake --build "$root/build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-4}"
