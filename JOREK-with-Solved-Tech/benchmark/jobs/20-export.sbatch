#!/bin/bash
#SBATCH --job-name=bench-export
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=00:58:00
# CPU node: advance each example by one time step with the export build and
# write the largest preconditioner block as $MATS/<case>.csr (zero-based,
# sorted, duplicates summed). All standalone solver runs read these files.
# The export build is JOREK with the export hook only; the input is unchanged
# apart from nstep_n = 1.
source "$BENCH/jobs/common.sh"
cpu_env
export OMP_NUM_THREADS=$CPU_THREADS MKL_NUM_THREADS=$CPU_THREADS I_MPI_PIN_DOMAIN=omp
work_dir export
mkdir -p "$MATS" || { echo "ERROR: cannot create MATS=$MATS"; exit 4; }
top=$OUT/export; mkdir -p "$top"
banner export
for cs in ${CASES:-$CASES_ALL}; do
  run=$W/$cs; prep_case "$cs" "$run"; cd "$run"
  sed -i -E 's/^( *nstep_n *=).*/\1 1/' input
  ex=$W/exp-$cs; mkdir -p "$ex"
  echo "=== $cs $(date -Is)"
  rc=0
  JOREK_EXPORT_DIR=$ex timeout 900 "$MPI_HOME/bin/mpirun" -n "$CPU_RANKS" "$BIN/jorek_mumps_export_$cs" < input > run.log 2>&1 || rc=$?
  grep -E 'JOREK_EXPORT' run.log | sort | uniq -c | head -8
  mkdir -p "$top/$cs"; cp input run.log "$top/$cs/"
  nmax=$(ls "$ex" | sed -n 's/^A_n\([0-9]*\)_r.*/\1/p' | sort -n | uniq | tail -1)
  [[ -n $nmax ]] || { echo "NO_EXPORT $cs rc=$rc: JOREK wrote no matrix; see $top/$cs/run.log"; exit 7; }
  "$BIN/coo2csr" "$MATS/$cs.csr" "$ex"/A_n${nmax}_r*.coo || { echo "CONVERT_FAIL $cs (disk full in MATS=$MATS?)"; exit 7; }
  echo "EXPORTED $cs n=$nmax rc=$rc"
  cd "$W"; rm -rf "$run" "$ex"
done
ls -la "$MATS"
echo EXPORT_OK
