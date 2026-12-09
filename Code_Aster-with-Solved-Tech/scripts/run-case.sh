#!/usr/bin/env bash
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
case ${1:-} in
  cylinder|sslp01a|sslp02a-wide) name=$1 ;;
  *) echo 'Usage: run-case.sh {cylinder|sslp01a|sslp02a-wide} NEW_OUTPUT_DIRECTORY' >&2; exit 2 ;;
esac
: "${2:?Provide a new output directory}" "${CA_REAL_DMUMPS:?Path to the libdmumps.so used to build Code_Aster}" "${PANGULU_WORKER_LIBRARY_PATH:?SDK and CUDA runtime library path}"
build=$(cd "${BUILD_DIR:-"$root/build"}" && pwd)
test -x "$build/pangulu_worker" && test -r "$build/libaster_pangulu.so" && test -r "$CA_REAL_DMUMPS" || { echo 'Missing compiled adapter or MUMPS library' >&2; exit 1; }
mkdir -p "$(dirname "$2")"
mkdir "$2"
out=$(cd "$2" && pwd)
export CA_CASE_TMP=$(mktemp -d "${TMPDIR:-/tmp}/aster-pangulu.XXXXXXXX")
trap 'rm -rf -- "$CA_CASE_TMP"' EXIT
cd "$out"
ln -s "$root/cases/$name/case.comm" model.comm
case $name in
  cylinder) python3 "$root/cases/$name/generate_mesh.py" mesh.mail; mesh='mail mesh.mail' ;;
  sslp01a) ln -s "$root/cases/$name/mesh.mail" mesh.mail; mesh='mail mesh.mail' ;;
  sslp02a-wide) ln -s "$root/cases/$name/mesh.mmed" mesh.mmed; mesh='mmed mesh.mmed' ;;
esac
threads=${OMP_NUM_THREADS:-40}
cat > case.export <<END
P time_limit 1200
P memory_limit 75000
P ncpus $threads
P mpi_nbcpu 1
P mpi_nbnoeud 1
F comm model.comm D 1
F $mesh D 20
F mess application.mess R 6
F rmed field.med R 80
END
export CA_PANGULU_WORKER="$build/pangulu_worker" CA_WORKER_LAUNCHER="$root/scripts/launch-worker.sh"
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
LD_PRELOAD="$build/libaster_pangulu.so" run_aster case.export >launcher.log 2>&1
test -s field.med && grep -E '\[PanguLU\].*relative_residual=.* status=0' application.mess launcher.log
