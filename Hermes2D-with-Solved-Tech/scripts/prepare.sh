#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
revision=b8c01ee64bb1c231e4cb7f7c9f3c39ea8549cc29
archive=hermes2d-b8c01ee.tar.gz
mkdir -p build
if [[ -e build/hermes2d ]]; then
    test "$(cat build/hermes2d/.revision)" = "$revision"
    exit 0
fi
tmp=$(mktemp -d build/source-XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
if [[ -f "vendor/$archive" ]]; then
    cp "vendor/$archive" "$tmp/$archive"
else
    curl -fLsS --retry 3 "https://codeload.github.com/hpfem/hermes2d/tar.gz/$revision" -o "$tmp/$archive"
fi
(cd "$tmp" && sha256sum -c ../../vendor/SHA256SUMS)
mkdir "$tmp/src"
tar xzf "$tmp/$archive" -C "$tmp/src" --strip-components=1
patch -s -d "$tmp/src" -p1 < adapter/compiler.patch
echo "$revision" > "$tmp/src/.revision"
mv -T "$tmp/src" build/hermes2d
