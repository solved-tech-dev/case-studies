#!/bin/bash
#SBATCH --job-name=bench-gpu-solvers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:20:00
# GPU node, standalone drivers on the exported matrices, 2 repetitions each:
#   PanguLU 26.48 with the example settings (reordering L0, reuse L2), without
#   and with 3 steps of host iterative refinement;
#   cuDSS 1.0.0 with its default configuration.
source "$BENCH/jobs/common.sh"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}
work_dir gpu-solvers
top=$OUT/solvers; mkdir -p "$top"; cd "$top"
banner gpu-solvers; need_gpu
for cs in ${CASES:-$CASES_ALL}; do
  [[ -s $MATS/$cs.csr ]] || { echo "ERROR: $MATS/$cs.csr is missing; run the export job first"; exit 7; }
  copy_file "$MATS/$cs.csr" "$W/$cs.csr"; m=$W/$cs.csr
  gpu_env
  echo "=== $cs pangulu"
  timeout 200 "$BIN/pangulu_drv" "$m" 0 2 > "$cs-pangulu.log" 2>&1; echo "rc=$?"
  grep -E '^BEST|relres|license' "$cs-pangulu.log" | tail -3
  echo "=== $cs pangulu + 3 refinement steps"
  timeout 200 "$BIN/pangulu_drv" "$m" 0 2 3 > "$cs-pangulu-ir3.log" 2>&1; echo "rc=$?"
  grep -E '^BEST|relres' "$cs-pangulu-ir3.log" | tail -2
  export LD_LIBRARY_PATH=$CUDA12/lib64
  echo "=== $cs cudss"
  timeout 150 "$BIN/cudss_drv" "$m" 0 0 2 > "$cs-cudss.log" 2>&1; echo "rc=$?"
  grep -E '^BEST|relres' "$cs-cudss.log" | tail -2
  rm -f "$m"
done
echo GPU_SOLVERS_OK
