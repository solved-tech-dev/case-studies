#!/bin/bash
#SBATCH --job-name=bench-deps-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=00:58:00
# CPU node: HDF5 1.14.6 and MUMPS 5.9.1 (MKL ScaLAPACK and BLAS, METIS and
# PORD orderings) under CPU_DEPS, built on the node that runs them. run.sh
# submits this job only when CPU_DEPS lacks them.
source "$BENCH/jobs/common.sh"
source "$BENCH/jobs/deps.sh"
cpu_env
work_dir deps-cpu
banner deps-cpu
NJ=$(nproc)
[[ -f $MKLROOT/include/mkl.h ]] || { echo "ERROR: MKLROOT/include/mkl.h not found on $(hostname) (MKLROOT=$MKLROOT)"; exit 5; }
have_hdf5 "$CPU_DEPS/hdf5" || build_hdf5 "$CPU_DEPS/hdf5" || exit 5
have_mumps "$CPU_DEPS/mumps" || build_mumps "$CPU_DEPS/mumps" \
  "-L$MKLROOT/lib -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64" \
  "-L$MKLROOT/lib -lmkl_$MKL_INTERFACE -lmkl_gnu_thread -lmkl_core -lgomp -lpthread -lm -ldl" \
  "-Dmetis" "-L$METIS/lib -lmetis -Wl,-rpath,$METIS/lib" "-I$METIS/include" "-O3 -march=native -DGEMMT_AVAILABLE" || exit 5
echo DEPS_CPU_OK
