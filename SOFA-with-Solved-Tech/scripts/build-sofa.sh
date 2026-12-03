#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
: "${SOFA_SRC:?Set SOFA_SRC to the patched SOFA checkout}"
build=${SOFA_BUILD:-$root/build/sofa}
if ! git -C "$SOFA_SRC" apply --reverse --check "$root/patches/sofa-direct.patch" 2>/dev/null; then
    echo "Apply patches/sofa-direct.patch to the documented SOFA revision first." >&2
    exit 1
fi
cmake -S "$SOFA_SRC" -B "$build" -DCMAKE_BUILD_TYPE=Release \
    -DSOFA_BUILD_TESTS=OFF -DSOFA_USE_MIMALLOC=OFF -DAPPLICATION_RUNSOFA=ON \
    -DPLUGIN_SOFA_GUI_BATCH=ON "$@"
cmake --build "$build" --parallel "${BUILD_JOBS:-4}" --target runSofa \
    Sofa.Component.AnimationLoop Sofa.Component.Constraint.Projective \
    Sofa.Component.IntegrationScheme.Backward Sofa.Component.LinearSolver.Direct \
    Sofa.Component.LinearSolver.Ordering Sofa.Component.LinearSystem Sofa.Component.Mass \
    Sofa.Component.SolidMechanics.FEM.Elastic Sofa.Component.StateContainer Sofa.Component.Topology.Container.Grid
