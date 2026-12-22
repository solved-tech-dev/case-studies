#!/usr/bin/env bash
set -euo pipefail
for key in roll plating film;do
  "$(dirname "$0")/run-case.sh" "$key" "${1:?Specify RUN_DIR}" "${2:-all}"
done
