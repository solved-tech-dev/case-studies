#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
case "${1:-}" in step-8|step-29|step-81) name=$1;; *) echo "Usage: $0 {step-8|step-29|step-81}" >&2; exit 2;; esac
: "${PANGULU_ROOT:?Set PANGULU_ROOT to your SDK}"
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-40}
mkdir -p "$root/runs"
work=$(mktemp -d "$root/runs/$name-XXXXXX")
for f in "$root/cases/$name/"*.prm; do if [[ -f "$f" ]]; then cp "$f" "$work/"; fi; done
cd "$work"
echo "Output directory: $work"
"$root/build/$name" 2>&1 | tee run.log
