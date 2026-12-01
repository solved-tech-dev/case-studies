# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
# Sourced by every job: reads the site file, defines the work layout, and
# prints hints for known errors when a job fails.
# Jobs receive BENCH, SITE, WORK and optionally OUT_DIR and CASES from run.sh.
set -o pipefail
umask 022
ulimit -c 0
: "${BENCH:?BENCH is not set; start jobs with benchmark/run.sh}"
: "${SITE:?SITE is not set; start jobs with benchmark/run.sh}"
ROOT=$(cd "$BENCH/.." && pwd)                  # JOREK-with-Solved-Tech
# shellcheck source=/dev/null
source "$SITE"
CASES_ALL="pellet aug_spi rmp tear"
JOREK_REV=eaf299a66774dc6af66a86c9fad6b369cc43a459   # tested JOREK revision (provenance/README.md)
WORK=${WORK:-$ROOT/_work/benchmark}
BIN=$WORK/bin
OUT=${OUT_DIR:-$WORK/round1}
JOB_ID=${SLURM_JOB_ID:-local$$}
JOB_START=$(date +%s)
mkdir -p "$OUT" "$BIN"

# work_dir NAME: node-local scratch, removed when the job ends; on failure the
# known-error scan runs first so the logs are still there.
work_dir() {
  W=$LOCAL/jorek-bench-$1-$JOB_ID
  mkdir -p "$W" || { echo "cannot create scratch directory $W (LOCAL=$LOCAL in $SITE)"; exit 4; }
  trap 'rc=$?; if (( rc != 0 )); then diagnose "$W" "$OUT"; fi; rm -rf "$W"; exit $rc' EXIT
}

diagnose() {
  local so=
  [[ -n ${SLURM_JOB_ID:-} ]] && so=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/.*StdOut=\(\S*\).*/\1/p')
  python3 "$BENCH/tools/diagnose.py" --since "$JOB_START" "$@" ${so:+"$so"} || true
}

# fill_template TEMPLATE OUTPUT: replace @NAME@ with the value of shell variable NAME
fill_template() {
  python3 - "$1" "$2" <<'EOF'
import os, re, sys
text = open(sys.argv[1]).read()
def rep(m):
    v = os.environ.get(m.group(1))
    if v is None:
        sys.exit(f"{sys.argv[1]}: @{m.group(1)}@ is not defined in the site file")
    return v
open(sys.argv[2], "w").write(re.sub(r"@([A-Z0-9_]+)@", rep, text))
EOF
}
MKL_INTERFACE=${MKL_INTERFACE:-gf_lp64}   # MKL interface layer for GNU Fortran: gf_lp64, or intel_lp64 where only that one is installed
export MPI_HOME FFTW_HOME GPU_HDF5 GPU_MUMPS SCALAPACK_HOME OPENBLAS_HOME CPU_DEPS METIS MKLROOT MKL_INTERFACE

case_field() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "$ROOT/cases/$1/case.json" "$2"; }

# copy_file SRC DST: dd instead of cp, which can hang on some NFS servers (copy_file_range)
copy_file() { dd if="$1" of="$2" bs=4M status=none; }

# prep_case CASE DIR: copy cases/<case>/input/ into a run directory (start.h5 becomes jorek_restart.h5)
prep_case() {
  local cs=$1 dir=$2 f
  mkdir -p "$dir"
  for f in "$ROOT/cases/$cs/input"/*; do
    if [[ $(basename "$f") == start.h5 ]]; then copy_file "$f" "$dir/jorek_restart.h5"
    else copy_file "$f" "$dir/$(basename "$f")"; fi
  done
}

cpu_env() {
  unset LD_LIBRARY_PATH LD_PRELOAD
  export LD_LIBRARY_PATH=$MKLROOT/lib${CPU_RUNTIME_LIBS:+:$CPU_RUNTIME_LIBS}
  export PATH=$MPI_HOME/bin:$PATH MKLROOT
  export I_MPI_F90=gfortran I_MPI_FC=gfortran I_MPI_CC=gcc I_MPI_CXX=g++
  export I_MPI_PIN=1 OMP_PROC_BIND=close OMP_PLACES=cores HDF5_USE_FILE_LOCKING=FALSE
}

gpu_env() {   # PanguLU 26.48 with the CUDA 13 runtime
  export LD_LIBRARY_PATH=$PANGULU_ROOT/lib:$CUDA13/lib64${GPU_RUNTIME_LIBS:+:$GPU_RUNTIME_LIBS}
  export PANGULU_LICENSE_PATHS HDF5_USE_FILE_LOCKING=FALSE
}

# need_gpu: stop early with a clear message when no GPU is visible
need_gpu() {
  if ! nvidia-smi --query-gpu=name,driver_version,memory.total,serial --format=csv,noheader; then
    echo "ERROR: no NVIDIA GPU is visible in this job. Request one in SLURM_GPU (e.g. --gres=gpu:1) and do not override CUDA_VISIBLE_DEVICES."
    exit 3
  fi
}

banner() {
  echo "##### $* $(hostname) $(date -Is)"
  echo "##### $(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -1); $(nproc) cores visible"
}
