#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
commit=5d2a06d2a4afe589468f96617080e7aabac3e4f2
digest=6d98ebec17620632c94a59d8dec1bdef09826e71001bb4e3a817775b893919e1
vendor="$root/vendor"
dest="$vendor/codeaster-17.5.0"
if [[ -f "$dest/wscript" && -f "$dest/astest/sslp01a.comm" ]]; then
  echo "$dest"
  exit 0
fi
stage=$(mktemp -d "$vendor/.prepare-XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
archive=${1:-"$stage/src.tar.gz"}
if [[ $# == 0 ]]; then
  curl -fL --retry 2 "https://gitlab.com/codeaster/src/-/archive/$commit/src-$commit.tar.gz" -o "$archive"
fi
echo "$digest  $archive" | sha256sum -c -
tar xzf "$archive" -C "$stage"
mv -T "$stage/src-$commit" "$dest"
echo "$dest"
