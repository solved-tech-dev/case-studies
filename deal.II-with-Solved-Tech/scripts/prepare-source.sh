#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
vendor="$root/vendor"
archive="$vendor/dealii-9.6.2.tar.gz"
digest=1051e332de3822488e91c2b0460681052a3c4c5ac261cdd7a6af784869a25523
mkdir -p "$vendor"
if [[ -f "$vendor/dealii-9.6.2/CMakeLists.txt" && $(cat "$vendor/dealii-9.6.2/VERSION") == 9.6.2 ]]; then
  printf '%s\n' "$vendor/dealii-9.6.2"
  exit 0
fi
if [[ ! -f "$archive" ]]; then
  tmp=$(mktemp "$vendor/.download-XXXXXX")
  trap 'rm -f -- "$tmp"' EXIT
  curl -fL --retry 2 https://codeload.github.com/dealii/dealii/tar.gz/refs/tags/v9.6.2 -o "$tmp"
  echo "$digest  $tmp" | sha256sum -c -
  mv "$tmp" "$archive"
fi
echo "$digest  $archive" | sha256sum -c -
if [[ ! -e "$vendor/dealii-9.6.2" ]]; then
  stage=$(mktemp -d "$vendor/.extract-XXXXXX")
  trap 'rm -rf -- "$stage"' EXIT
  tar xzf "$archive" -C "$stage"
  mv "$stage/dealii-9.6.2" "$vendor/"
fi
printf '%s\n' "$vendor/dealii-9.6.2"
