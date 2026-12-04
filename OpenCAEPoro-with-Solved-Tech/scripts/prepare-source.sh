#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash scripts/prepare-source.sh UPSTREAM_GIT_CLONE NEW_SOURCE_DIR" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")/.." && pwd)
revision=d832178b90a469c8ff5f6ba52c5868175deb7df5
git -C "$1" cat-file -e "$revision^{commit}"
dest=$2
mkdir -p -- "$(dirname "$dest")"
# Extract the pinned tree into a fresh directory, leaving the user's clone intact.
mkdir -- "$dest"
git -C "$1" archive "$revision" CMakeLists.txt LICENSE external include main modules src examples/spe10 | tar -x -C "$dest"
cp -R "$here/overlay/." "$dest/"
printf 'Prepared OpenCAEPoro %s in %s\n' "$revision" "$dest"
