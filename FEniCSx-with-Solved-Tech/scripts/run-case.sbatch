#!/usr/bin/env bash
#SBATCH --job-name=fenicsx
#SBATCH --nodes=1
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --ntasks-per-core=1
#SBATCH --threads-per-core=1
#SBATCH --mem=52G
#SBATCH --time=00:20:00
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export NP="$SLURM_NTASKS"
exec bash scripts/run-all.sh "$@"
