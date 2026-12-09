#!/usr/bin/env bash
#SBATCH --job-name=kratos-linglong
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=00:15:00
#SBATCH --output=%x-%j.out
set -euo pipefail
: "${KRATOS_BUNDLE:?Set KRATOS_BUNDLE to this package directory}"
: "${KRATOS_INSTALL_DIR:?Set KRATOS_INSTALL_DIR to the Kratos installation}"
if [[ -n ${KRATOS_ENV_SCRIPT:-} ]]; then source "$KRATOS_ENV_SCRIPT"; fi
export PYTHONPATH="$KRATOS_INSTALL_DIR${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$KRATOS_INSTALL_DIR/libs${CUDA_HOME:+:$CUDA_HOME/lib64}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-20}
exec "${PYTHON:-python3}" "$KRATOS_BUNDLE/scripts/run-case.py" "$@"
