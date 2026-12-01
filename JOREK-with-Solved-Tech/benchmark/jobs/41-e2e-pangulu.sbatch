#!/bin/bash
#SBATCH --job-name=bench-e2e-pangulu
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=00:20:00
# GPU node, in-JOREK PanguLU: tools/run_case.py (2 ranks x 8 threads, L0/L2),
# then the case check. run.sh submits two jobs per round, CASES="pellet aug_spi"
# and CASES="rmp tear", to stay within a 20-minute limit.
source "$BENCH/jobs/common.sh"
gpu_env
work_dir e2e-pangulu
top=$OUT/e2e-pangulu; mkdir -p "$top"
banner e2e-pangulu; need_gpu
for cs in ${CASES:-$CASES_ALL}; do
  echo "=== $cs $(date -Is)"
  rc=0
  timeout 560 python3 "$ROOT/tools/run_case.py" "$cs" --output "$W/$cs" --binary "$BIN/jorek_pangulu_$cs" --mpirun "$MPI_HOME/bin/mpirun -s all" \
    > "$W/$cs.validate" 2>&1 || rc=$?
  tail -12 "$W/$cs.validate"; echo "rc=$rc"
  mkdir -p "$top/$cs"
  cp "$W/$cs.validate" "$top/$cs/validate.out"; echo $rc > "$top/$cs/exitcode"
  for f in input application.log validation.json jorek00001.h5 jorek000001.h5; do [[ -f $W/$cs/$f ]] && copy_file "$W/$cs/$f" "$top/$cs/$f"; done
  rm -rf "$W/$cs"
done
echo E2E_PANGULU_OK
