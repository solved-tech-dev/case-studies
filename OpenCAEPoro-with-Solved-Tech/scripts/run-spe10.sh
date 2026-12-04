#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "Usage: bash scripts/run-spe10.sh {impec-amg|fim-ilu0|fim-cpr|fim-fasp-pressure|fim-fasp} CASE_DIR NEW_RUN_DIR" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")/.." && pwd)
cfg="$here/examples/configs"
build=$(cd "${OCP_BUILD_DIR:-$here/work/build}" && pwd)
case_dir=$(cd "$2" && pwd)
binary="$build/main/testOpenCAEPoro"
provider="$build/plugins/cpr_pressure"
method=FIM
export OCP_FASP_PRESSURE_BACKEND=fasp
case "$1" in
    impec-amg) method=IMPEC; export OCP_LINEAR_SOLVER=linglongamg ;;
    fim-ilu0) export OCP_LINEAR_SOLVER=xianzhikrylov ;;
    fim-cpr) export OCP_LINEAR_SOLVER=xianzhikrylov_cpr OCP_CPR_AMG_BACKEND=linglongamg ;;
    fim-fasp-pressure) export OCP_LINEAR_SOLVER=fasp OCP_FASP_PRESSURE_BACKEND=linglongamg ;;
    fim-fasp) export OCP_LINEAR_SOLVER=fasp ;;
    *) echo "Unknown route: $1" >&2; exit 2 ;;
esac
if [[ ! -x "$binary" ]]; then echo "Missing executable: $binary" >&2; exit 1; fi
if [[ "$1" == fim-cpr && ! -f "$provider/libxk_cpr_pressure_provider.so" ]]; then
    echo "Missing CPR plugin in $provider" >&2; exit 1
fi
actual=$(awk '$1=="METHOD" {while(getline) if(NF && $1 !~ /^--/) {print $1;exit}}' "$case_dir/spe10.data")
if [[ "$actual" != "$method" ]]; then echo "Route $1 requires a $method input deck, got $actual" >&2; exit 1; fi
for name in poro permx permy permz pvt scal; do
    [[ -f "$case_dir/$name.inc" ]] || { echo "Missing $case_dir/$name.inc" >&2; exit 1; }
done
: "${LINGLONGAMG_DIR:?Set LINGLONGAMG_DIR}"
: "${XIANZHIKRYLOV_DIR:?Set XIANZHIKRYLOV_DIR}"
amg=$(cd "$LINGLONGAMG_DIR" && pwd)
xk=$(cd "$XIANZHIKRYLOV_DIR" && pwd)
export LD_LIBRARY_PATH="$provider:$amg/lib:$amg/lib64:$xk/lib${CUDA_HOME:+:$CUDA_HOME/lib64}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p -- "$(dirname "$3")"
mkdir -- "$3"
cd -- "$3"
cp "$case_dir/spe10.data" .
for name in poro permx permy permz pvt scal; do ln -s "$case_dir/$name.inc" .; done
cp "$cfg/cpr.fasp" bsr.fasp
cp "$cfg/csr.fasp" "$cfg/linglongamg.json" .
if [[ "$1" == fim-ilu0 ]]; then cp "$cfg/spe10-ilu0.json" solver.json; else cp "$cfg/spe10-cpr.json" solver.json; fi
export OCP_LINGLONGAMG_CONFIG="$cfg/linglongamg-impec.json" OCP_XIANZHIKRYLOV_CONFIG="$PWD/solver.json"
export OCP_FASP_LINGLONGAMG_CONFIG="$PWD/linglongamg.json"
export OCP_CPR_TIMING=1 OCP_SOLVER_TIMING=1 OCP_VERIFY_LINEAR_SOLVE=1 OCP_LINGLONGAMG_VERIFY=1
export OCP_PROFILE_XIANZHIKRYLOV=1 OCP_FIM_CUT_ON_LINEAR_LIMIT=1 OCP_FIM_AUDIT=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=close
export OPENBLAS_NUM_THREADS=1
"$binary" spe10.data 2>&1 | tee run.log
