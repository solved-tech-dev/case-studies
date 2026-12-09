#!/usr/bin/env bash
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
: "${PANGULU_ROOT:?Path to PanguLU SDK}" "${MUMPS_INCLUDE_DIR:?Path to the matching dmumps_struc.h}"
build=${BUILD_DIR:-"$root/build"}
mkdir -p "$build"
"${CC:-cc}" -std=c11 -O2 -fPIC -shared "$root/adapter/matrix_bridge.c" "$root/adapter/worker_io.c" "$root/adapter/mumps_lifecycle.c" -lm -ldl -o "$build/libbridge.so"
"${FC:-gfortran}" -O2 -fPIC -shared -I"$MUMPS_INCLUDE_DIR" "$root/adapter/dmumps_hook.F90" -L"$build" -lbridge -Wl,-rpath,'$ORIGIN' -o "$build/libaster_pangulu.so"
"${CXX:-c++}" -std=c++17 -O2 -I"$PANGULU_ROOT/include" "$root/adapter/pangulu_worker.cc" -L"$PANGULU_ROOT/lib" -Wl,-rpath,"$PANGULU_ROOT/lib" -Wl,--allow-shlib-undefined -lpangulu -o "$build/pangulu_worker"
