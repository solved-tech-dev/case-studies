#!/bin/bash
#SBATCH --job-name=bench-e2e-mumps
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=00:58:00
# CPU node, in-JOREK baseline: unmodified JOREK eaf299a6 with MUMPS and the
# example input as published (same steps as the PanguLU runs), only launched
# with CPU_RANKS ranks x CPU_THREADS threads. JOREK's own MUMPS settings apply.
source "$BENCH/jobs/common.sh"
cpu_env
export OMP_NUM_THREADS=$CPU_THREADS MKL_NUM_THREADS=$CPU_THREADS I_MPI_PIN_DOMAIN=omp
work_dir e2e-mumps
top=$OUT/e2e-mumps; mkdir -p "$top"
banner e2e-mumps
for cs in ${CASES:-$CASES_ALL}; do
  run=$W/$cs; prep_case "$cs" "$run"; cd "$run"
  echo "=== $cs $(date -Is)"
  rc=0
  timeout 900 "$MPI_HOME/bin/mpirun" -n "$CPU_RANKS" "$BIN/jorek_mumps_upstream_$cs" < input > application.log 2>&1 || rc=$?
  echo "rc=$rc"; grep -cE 'Elapsed time factorize' application.log
  mkdir -p "$top/$cs"; cp input application.log "$top/$cs/"; echo $rc > "$top/$cs/exitcode"
  cd "$W"; rm -rf "$run"
done
echo E2E_MUMPS_OK
