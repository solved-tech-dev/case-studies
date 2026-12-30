#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
name=firedrake-2025.10.4
file="$name.tar.gz"
url="https://files.pythonhosted.org/packages/a5/8f/8bfa785b2b5e775728c50ca1ed4d04394070796edd39e0dc41d2ba118bb1/$file"
if [[ ! -f vendor/$file ]]; then
    tmp=$(mktemp -d vendor/download.XXXXXXXX)
    trap 'rm -rf "$tmp"' EXIT
    curl -fsSL --retry 3 "$url" -o "$tmp/$file"
    (cd "$tmp" && sha256sum -c ../SHA256SUMS)
    mv "$tmp/$file" vendor/
fi
(cd vendor && sha256sum -c SHA256SUMS)
mkdir -p build
if [[ ! -e build/$name ]]; then
    tar -xzf "vendor/$file" -C build
fi
test -f "build/$name/pyproject.toml"
