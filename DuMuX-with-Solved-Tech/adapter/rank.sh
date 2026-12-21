#!/bin/bash
set -euo pipefail
rank=${OMPI_COMM_WORLD_RANK:-${SLURM_PROCID:?}}
export OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 DUMUX_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset OMP_PLACES OMP_PROC_BIND DMX_PLUGIN
# Slurm grants a physical core with both SMT siblings. Run on just one.
allowed=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/self/status)
cpu=${allowed%%[,-]*}
taskset -pc "$cpu" "$$" >/dev/null
if [[ $rank == 0 ]]; then
    export DMX_PLUGIN="$MPI20_BIN/libistl20.so"
    export LD_PRELOAD="libmpi.so.40${LD_PRELOAD:+:$LD_PRELOAD}"
    exec "$DMX_MODEL" params.input
else
    exec "$MPI20_BIN/worker"
fi
