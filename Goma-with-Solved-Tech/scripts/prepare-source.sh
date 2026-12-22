#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case ${1:?Specify Goma revision} in
  709cfe59)
    rev=709cfe598581b40c538ca7ef0515bb43d49ec063
    checksum=fcb6c7281d8ce3ea14dfa1f79087d6b0661857fb00ac18ca603e9ee0fe698f6f;;
  90474e77)
    rev=90474e778ecef04cc91974c103b88b24b138467c
    checksum=0c3b2a478440e787601c7107299422ddfbee09423e1a9fc0e4be10d0d83af531;;
  *) echo "Unsupported revision" >&2; exit 2;;
esac
file=vendor/goma-$1.tar.gz
mkdir -p build vendor
temp=$(mktemp -d build/prepare.XXXXXXXX)
trap 'rm -rf "$temp"' EXIT
if [[ ! -f $file ]];then
  curl -fLsS --retry 3 "https://codeload.github.com/goma/goma/tar.gz/$rev" -o "$temp/goma.tar.gz"
  echo "$checksum  $temp/goma.tar.gz" | sha256sum -c -
  mv "$temp/goma.tar.gz" "$file"
fi
echo "$checksum  $file" | sha256sum -c -
mkdir "$temp/src"
tar xzf "$file" --strip-components=1 -C "$temp/src"
patch -d "$temp/src" -p1 <adapter/goma.patch
if [[ $1 == 90474e77 ]];then patch -d "$temp/src" -p1 <adapter/goma-7.9.patch; fi
cp adapter/export_csr.h "$temp/src/src/"
if [[ -d "build/goma-src-$1" ]];then
  diff -qr "$temp/src" "build/goma-src-$1" || { echo 'Source changed. Move the old build directory aside first.' >&2;exit 1; }
else
  mv "$temp/src" "build/goma-src-$1"
fi
