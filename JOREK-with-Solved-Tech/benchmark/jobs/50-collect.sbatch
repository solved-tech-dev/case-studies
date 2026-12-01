#!/bin/bash
#SBATCH --job-name=bench-collect
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:10:00
# Summarize all rounds (median per value) into $WORK/report/ and draw the figures.
source "$BENCH/jobs/common.sh"
banner collect
"$BENCH/plot.sh" --output "$WORK/report" ${ROUND_DIRS:-$OUT}
echo COLLECT_OK
