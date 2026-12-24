#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
revision=9faf13dd8f1128dd75ed233a9627027b0422c3f7
archive=vendor/chrono-10.0.0.tar.gz
mkdir -p build
if [[ ! -e build/chrono ]]; then
    tmp=$(mktemp -d build/source-XXXXXXXX)
    trap 'rm -rf "$tmp"' EXIT
    if [[ -f "$archive" ]]; then
        if command -v sha256sum >/dev/null; then
            sha256sum -c vendor/SHA256SUMS
        else
            shasum -a 256 -c vendor/SHA256SUMS
        fi
        tar -xzf "$archive" -C "$tmp"
        # The archive has no .git metadata. Do not search unrelated parent repositories.
        sed "s/^get_git_head_revision(GIT_REFSPEC VCS_REVISION)$/set(VCS_REVISION $revision)/" "$tmp/chrono/CMakeLists.txt" > "$tmp/pinned.cmake"
        mv "$tmp/pinned.cmake" "$tmp/chrono/CMakeLists.txt"
    else
        git clone --filter=blob:none --no-checkout --depth 1 --branch 10.0.0 \
            https://github.com/projectchrono/chrono.git "$tmp/chrono"
        git -C "$tmp/chrono" sparse-checkout init --cone
        git -C "$tmp/chrono" sparse-checkout set cmake src template_project data/models/tractor_wheel
        git -C "$tmp/chrono" checkout --detach "$revision"
        test "$(git -C "$tmp/chrono" rev-parse HEAD)" = "$revision"
    fi
    printf '%s\n' "$revision" > "$tmp/chrono/.source-revision"
    mv "$tmp/chrono" build/chrono
fi
test "$(cat build/chrono/.source-revision)" = "$revision"
if [[ ! -e build/mesh ]]; then
    mesh=$(mktemp -d build/mesh-XXXXXXXX)
    python3 cases/wheel/refine.py build/chrono/data/models/tractor_wheel/tractor_wheel_fine.INP "$mesh"
    mv "$mesh" build/mesh
fi
test -s build/mesh/wheel2.faces
test -s build/mesh/wheel2.INP
