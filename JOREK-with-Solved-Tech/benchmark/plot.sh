#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
# Summarize measurement rounds and draw the figures; needs only Python 3 and
# matplotlib (h5py for the simulation figures). Without arguments it uses the
# published raw data in benchmark/data/.
#   benchmark/plot.sh                                   published data → _work/benchmark/report/
#   benchmark/plot.sh --output DIR ROUND_DIR [...]      your own rounds
set -euo pipefail
BENCH=$(cd "$(dirname "$0")" && pwd)
OUTPUT=$BENCH/../_work/benchmark/report
if [[ ${1:-} == --output ]]; then OUTPUT=$2; shift 2; fi
if (( $# == 0 )); then set -- "$BENCH"/data/round*; fi
mkdir -p "$OUTPUT"
python3 "$BENCH/tools/collect.py" --output "$OUTPUT" "$@"
if python3 -c 'import matplotlib' 2> /dev/null; then
  python3 "$BENCH/tools/perf_charts.py" "$OUTPUT/numbers.json" "$OUTPUT/figures" > /dev/null && echo "figures: $OUTPUT/figures/perf_*.png"
  h5=$1/e2e-pangulu
  if [[ -f $h5/pellet/jorek000001.h5 && -f $h5/aug_spi/jorek000001.h5 && -f $h5/rmp/jorek000001.h5 ]]; then
    if python3 -c 'import h5py' 2> /dev/null; then
      python3 "$BENCH/tools/sim_plot.py" "$h5" "$OUTPUT/figures" > /dev/null && echo "simulation figures: $OUTPUT/figures/"
    else
      echo "note: h5py not installed; simulation figures skipped (pip install h5py)"
    fi
  else
    echo "note: simulation figures need the JOREK output files of a run (not part of benchmark/data); cases/*/field.png show them"
  fi
else
  echo "note: matplotlib not installed; numbers.json and check.md written, figures skipped (pip install matplotlib)"
fi
echo "summary: $OUTPUT/check.md"
