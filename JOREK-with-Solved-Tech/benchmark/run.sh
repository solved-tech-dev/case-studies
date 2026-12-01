#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
# One-command benchmark: build, export the matrices, measure all solvers for
# several rounds, summarize and draw the figures. See benchmark/README.md.
#
#   benchmark/run.sh --site benchmark/sites/ssslab.env            submit everything to Slurm
#   benchmark/run.sh --site my.env --check                        check the site only
#   benchmark/run.sh --site my.env --local                        run all jobs here, one after another
#   benchmark/run.sh --site my.env --diagnose                     scan the logs of the last run for known errors
# Options: --rounds N (default 3)  --cases "pellet rmp"  --skip-build  --skip-export
#          --work DIR (default _work/benchmark)  --dry-run (print the sbatch commands)
set -euo pipefail
BENCH=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$BENCH/.." && pwd)
SITE=${SITE:-} ROUNDS=3 CASES= SKIP_BUILD=0 SKIP_EXPORT=0 MODE=slurm ACTION=run DRY=0 WORK=$ROOT/_work/benchmark
while (( $# )); do
  case $1 in
    --site) SITE=$2; shift ;;
    --rounds) ROUNDS=$2; shift ;;
    --cases) CASES=$2; shift ;;
    --work) WORK=$2; shift ;;
    --skip-build) SKIP_BUILD=1 ;;
    --skip-export) SKIP_EXPORT=1 ;;
    --local) MODE=local ;;
    --check) ACTION=check ;;
    --diagnose) ACTION=diagnose ;;
    --dry-run) DRY=1 ;;
    -h|--help) sed -n '4,13p' "$0"; exit 0 ;;
    *) echo "unknown option $1 (see --help)"; exit 2 ;;
  esac
  shift
done
if [[ -z $SITE ]]; then
  echo "No site file. Copy benchmark/site.env.example, fill in the paths and pass --site FILE"
  echo "(the reference cluster uses --site benchmark/sites/ssslab.env)."
  exit 2
fi
[[ -f $SITE ]] || { echo "site file not found: $SITE"; exit 2; }
SITE=$(cd "$(dirname "$SITE")" && pwd)/$(basename "$SITE")
mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd)
export BENCH SITE WORK
set -a; source "$SITE"; set +a
JOREK_REV=eaf299a66774dc6af66a86c9fad6b369cc43a459

if [[ $ACTION == diagnose ]]; then
  if command -v sacct > /dev/null && [[ -f $WORK/last-jobs.txt ]]; then
    sacct -n -X -j "$(tr '\n' ',' < "$WORK/last-jobs.txt" | sed 's/,$//')" -o JobID,JobName%22,State,ExitCode,Elapsed || true
  fi
  exec python3 "$BENCH/tools/diagnose.py" "$WORK"
fi

if [[ ! -d $JOREK_GIT/.git ]]; then
  echo "Cloning JOREK into $JOREK_GIT"
  git clone -q https://github.com/iterorganization/JOREK.git "$JOREK_GIT" || { echo "git clone failed; clone JOREK yourself into JOREK_GIT=$JOREK_GIT"; exit 3; }
fi
git -C "$JOREK_GIT" cat-file -e "$JOREK_REV^{commit}" 2> /dev/null || git -C "$JOREK_GIT" fetch -q origin || true

echo "== Checking site $(basename "$SITE")"
pf=(--rounds "$ROUNDS"); [[ $MODE == local ]] && pf+=(--local)
(( SKIP_BUILD )) && pf+=(--skip-build); (( SKIP_EXPORT )) && pf+=(--skip-export)
python3 "$BENCH/tools/preflight.py" "${pf[@]}" || { echo "Fix the problems above, then run again."; exit 3; }
[[ $ACTION == check ]] && exit 0

round_dir() { [[ $1 == 1 ]] && echo "$WORK/round1" || echo "$WORK/round$1"; }
for k in $(seq 1 "$ROUNDS"); do
  od=$(round_dir "$k")
  if [[ -e $od/solvers || -e $od/e2e-mumps || -e $od/e2e-pangulu ]]; then
    echo "$od already holds results; move it away or pass --work DIR for a new run."; exit 2
  fi
done

# HDF5 and MUMPS: built by jobs 05/06 when missing under CPU_DEPS, GPU_HDF5, GPU_MUMPS
source "$BENCH/jobs/deps.sh"
DEPS_SRC=${DEPS_SRC:-$WORK/deps-src}; export DEPS_SRC
need_cpu_deps=0 need_gpu_deps=0
if [[ -n ${MKL_PIP_VERSION:-} ]] && ! have_mkl "$MKLROOT" && (( ! DRY )); then
  echo "== Installing oneMKL $MKL_PIP_VERSION into MKLROOT=$MKLROOT"
  install_mkl "$MKL_PIP_VERSION" "$MKLROOT" || exit 3
fi
if (( ! SKIP_BUILD )); then
  { have_hdf5 "$CPU_DEPS/hdf5" && have_mumps "$CPU_DEPS/mumps"; } || need_cpu_deps=1
  { have_hdf5 "$GPU_HDF5" && have_mumps "$GPU_MUMPS"; } || need_gpu_deps=1
  if (( need_cpu_deps || need_gpu_deps )) && (( ! DRY )); then
    echo "== HDF5/MUMPS missing (cpu=$need_cpu_deps gpu=$need_gpu_deps): fetching sources into $DEPS_SRC"
    fetch_sources || exit 3
  fi
fi

# ---- local mode: every job on this node, in order ----
if [[ $MODE == local ]]; then
  run_local() {  # run_local JOB OUT_DIR [CASES]
    local job=$1 od=$2 cs=${3:-$CASES} log
    mkdir -p "$od/slurm"; log=$od/slurm/${job%.sbatch}-local.out
    echo "== $job → $log"
    (( DRY )) && return 0
    if ! env OUT_DIR="$od" CASES="$cs" SLURM_CPUS_PER_TASK="$(nproc)" bash "$BENCH/jobs/$job" > "$log" 2>&1; then
      tail -20 "$log"; python3 "$BENCH/tools/diagnose.py" "$log" "$od"; echo "Stopped: $job failed."; exit 4
    fi
  }
  od1=$(round_dir 1)
  (( need_cpu_deps )) && run_local 05-build-deps-cpu.sbatch "$od1"
  (( need_gpu_deps )) && run_local 06-build-deps-gpu.sbatch "$od1"
  (( SKIP_BUILD )) || { run_local 10-build-cpu.sbatch "$od1"; run_local 11-build-gpu.sbatch "$od1"; }
  (( SKIP_EXPORT )) || run_local 20-export.sbatch "$od1"
  dirs=
  for k in $(seq 1 "$ROUNDS"); do
    od=$(round_dir "$k"); dirs="$dirs $od"
    for j in 30-cpu-solvers 31-gpu-solvers 40-e2e-mumps 41-e2e-pangulu; do run_local $j.sbatch "$od"; done
  done
  (( DRY )) || ROUND_DIRS="${dirs# }" bash "$BENCH/jobs/50-collect.sbatch"
  echo "Done: $WORK/report/check.md and $WORK/report/figures/"
  exit 0
fi

# ---- Slurm mode ----
no_excl=$(tr ' ' '\n' <<< "$SLURM_CPU" | grep -v -- '--exclusive' | tr '\n' ' ')
sub() {  # sub DEPENDENCIES JOB SLURM_OPTIONS OUT_DIR [CASES]; prints the job id
  local dep=$1 job=$2 opts=$3 od=$4 cs=${5:-$CASES}
  mkdir -p "$od/slurm"
  local cmd=(sbatch --parsable ${QOS:+--qos="$QOS"} $opts "--export=ALL,BENCH=$BENCH,SITE=$SITE,WORK=$WORK,OUT_DIR=$od${cs:+,CASES=$cs}${ROUND_DIRS:+,ROUND_DIRS=$ROUND_DIRS}"
             ${dep:+--dependency=afterok:$dep} -o "$od/slurm/%x-%j.out" "$BENCH/jobs/$job")
  if (( DRY )); then echo "${cmd[*]}" >&2; echo "dry$RANDOM"; return; fi
  local id; id=$("${cmd[@]}") || { echo "sbatch failed for $job; see the message above (QOS, partition, account?)" >&2; exit 4; }
  echo "$id" >> "$WORK/last-jobs.txt"; echo "$id"
}
: > "$WORK/last-jobs.txt"
od1=$(round_dir 1)
cpu_build= gpu_build= export_job= cpu_deps= gpu_deps=
(( need_cpu_deps )) && cpu_deps=$(sub "" 05-build-deps-cpu.sbatch "$SLURM_CPU" "$od1")
(( need_gpu_deps )) && gpu_deps=$(sub "" 06-build-deps-gpu.sbatch "$SLURM_GPU_BUILD" "$od1")
if (( ! SKIP_BUILD )); then
  cpu_build=$(sub "$cpu_deps" 10-build-cpu.sbatch "$SLURM_CPU" "$od1")
  gpu_build=$(sub "$gpu_deps" 11-build-gpu.sbatch "$SLURM_GPU_BUILD" "$od1")
fi
(( SKIP_EXPORT )) || export_job=$(sub "$cpu_build" 20-export.sbatch "$SLURM_CPU" "$od1")
cpu_dep=$(echo "$export_job:$cpu_build" | sed 's/^:*//; s/:*$//')
gpu_dep=$(echo "$export_job:$gpu_build" | sed 's/^:*//; s/:*$//')
meas= dirs= summary=
for k in $(seq 1 "$ROUNDS"); do
  od=$(round_dir "$k"); dirs="$dirs $od"
  ids="$(sub "$cpu_dep" 30-cpu-solvers.sbatch "$SLURM_CPU" "$od"):$(sub "$gpu_dep" 31-gpu-solvers.sbatch "$SLURM_GPU" "$od")"
  ids="$ids:$(sub "$cpu_build" 40-e2e-mumps.sbatch "$SLURM_CPU" "$od")"
  if [[ -n $CASES ]]; then
    ids="$ids:$(sub "$gpu_build" 41-e2e-pangulu.sbatch "$SLURM_GPU" "$od")"
  else
    ids="$ids:$(sub "$gpu_build" 41-e2e-pangulu.sbatch "$SLURM_GPU" "$od" "pellet aug_spi"):$(sub "$gpu_build" 41-e2e-pangulu.sbatch "$SLURM_GPU" "$od" "rmp tear")"
  fi
  meas=${meas:+$meas:}$ids; summary="$summary
  round $k    $ids → $od"
done
# afterany: summarize whatever finished, so a failed job still leaves a report that names it
ROUND_DIRS="${dirs# }"
collect=$(ROUND_DIRS=$ROUND_DIRS sub "" 50-collect.sbatch "$no_excl --dependency=afterany:$meas" "$od1" "")
cat << EOF
Submitted${QOS:+ (qos=$QOS)}:
  dependencies cpu=${cpu_deps:-present} gpu=${gpu_deps:-present}
  build        cpu=${cpu_build:-skipped} gpu=${gpu_build:-skipped}
  export       ${export_job:-skipped}
  measurement  (cpu solvers:gpu solvers:JOREK+MUMPS:JOREK+PanguLU)$summary
  summary      $collect → $WORK/report/check.md, numbers.json, figures/
Job logs: <round>/slurm/. If something fails: benchmark/run.sh --site $SITE --diagnose
EOF
