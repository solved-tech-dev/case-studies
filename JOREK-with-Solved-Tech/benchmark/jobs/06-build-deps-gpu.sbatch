#!/bin/bash
#SBATCH --job-name=bench-deps-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=00:20:00
# GPU toolchain node (no GPU is used): HDF5 1.14.6 and MUMPS 5.9.1
# (ScaLAPACK, OpenBLAS, PORD ordering) under GPU_HDF5 and GPU_MUMPS for the
# JOREK + PanguLU build, with the same compilers as 11-build-gpu. run.sh
# submits this job only when they are missing.
source "$BENCH/jobs/common.sh"
source "$BENCH/jobs/deps.sh"
work_dir deps-gpu
banner deps-gpu
NJ=${SLURM_CPUS_PER_TASK:-$(nproc)}
export PATH=$MPI_HOME/bin:$PATH
have_hdf5 "$GPU_HDF5" || build_hdf5 "$GPU_HDF5" || exit 5
have_mumps "$GPU_MUMPS" || build_mumps "$GPU_MUMPS" \
  "-L$SCALAPACK_HOME/lib -lscalapack -Wl,-rpath,$SCALAPACK_HOME/lib" \
  "-L$OPENBLAS_HOME/lib -lopenblas -Wl,-rpath,$OPENBLAS_HOME/lib" "" "" "" "-O2" || exit 5
echo DEPS_GPU_OK
