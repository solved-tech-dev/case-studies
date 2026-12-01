#!/bin/bash
#SBATCH --job-name=bench-cpu-solvers
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=00:58:00
# CPU node, standalone drivers on the exported matrices, library defaults:
#   MUMPS 5.9.1: CPU_RANKS x CPU_THREADS, no ICNTL changed, 3 repetitions;
#   MKL PARDISO: pardisoinit defaults, MKL's default thread count, 2 repetitions.
# Set MUMPS_ICNTL or PARDISO_IPARM to study other settings; the logs record them.
source "$BENCH/jobs/common.sh"
cpu_env
work_dir cpu-solvers
top=$OUT/solvers; mkdir -p "$top"; cd "$top"
banner cpu-solvers
for cs in ${CASES:-$CASES_ALL}; do
  [[ -s $MATS/$cs.csr ]] || { echo "ERROR: $MATS/$cs.csr is missing; run the export job first"; exit 7; }
  copy_file "$MATS/$cs.csr" "$W/$cs.csr"; m=$W/$cs.csr
  echo "=== $cs mumps ${CPU_RANKS}x${CPU_THREADS}"
  (export OMP_NUM_THREADS=$CPU_THREADS MKL_NUM_THREADS=$CPU_THREADS I_MPI_PIN_DOMAIN=omp
   timeout 500 mpirun -n "$CPU_RANKS" "$BIN/mumps_drv" "$m" 3 > "$cs-mumps.log" 2>&1); echo "rc=$?"
  grep -E '^BEST|relres' "$cs-mumps.log" | tail -2
  echo "=== $cs pardiso"
  (unset OMP_NUM_THREADS MKL_NUM_THREADS OMP_PROC_BIND OMP_PLACES
   timeout 900 "$BIN/pardiso_drv" "$m" 2 > "$cs-pardiso.log" 2>&1); echo "rc=$?"
  grep -E '^BEST|relres' "$cs-pardiso.log" | tail -2
  rm -f "$m"
done
echo CPU_SOLVERS_OK
