#!/usr/bin/env bash
set -euo pipefail
umask 077
root=$(cd "$(dirname "$0")/.." && pwd)
key=${1:?Usage: run-case.sh roll|plating|film RUN_DIR [all|assemble|solve]}
out=${2:?Supply a working directory}
mode=${3:-all}
case "$key" in roll|plating|film) ;; *) echo "Unknown case" >&2; exit 2;;esac
case "$mode" in all|assemble|solve) ;; *) exit 2;;esac
python=${PYTHON:-python3}
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [[ $mode != solve ]];then
  "$python" "$root/cases/prepare.py" "$key" "$out"
fi
cd "$out/$key"
read -r input policy use_aprepro revision < <("$python" -c 'import json; m=json.load(open("model.json"));print(m["input"],m["ordering"],int(m["aprepro"]),m["source"])')
if [[ $mode != solve ]];then
  args=()
  if [[ $use_aprepro == 1 ]];then args=(-a);fi
  GOMA_EXPORT_FIRST=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    "$root/build/goma-$revision/goma" "${args[@]}" -i "$input" >assembly.log 2>&1
  grep GOMA_EXPORTED assembly.log
  test -s system.bin
  sha256sum system.bin > input.sha256
fi
if [[ $mode != assemble ]];then
  policy=${GOMA_ORDERING:-$policy}
  case "$policy" in ND-L0|ND-L1) ;; *) echo "Expected GOMA_ORDERING=ND-L0 or ND-L1" >&2;exit 2;;esac
  sha256sum -c input.sha256
  export OMP_NUM_THREADS=${GOMA_HOST_THREADS:-40} OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
  attempt=$(mktemp -d solve.XXXXXXXX)
  "$root/build/pangulu_solver" system.bin "$policy" "$attempt/solution.f64" 2>&1 | tee "$attempt/solver.log"
  echo "Solution: $PWD/$attempt/solution.f64"
fi
