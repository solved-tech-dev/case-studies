#!/bin/bash
#SBATCH --job-name=bench-build-cpu
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=00:58:00
# CPU node: build unmodified JOREK for the in-JOREK MUMPS baseline, the same
# source plus the export hook (src/patch_export.py) for writing the matrices,
# and the standalone tools coo2csr, mumps_drv and pardiso_drv.
# pellet and tear share one executable (model303, n_period=1).
source "$BENCH/jobs/common.sh"
cpu_env
work_dir build-cpu
banner build-cpu
[[ -f $MKLROOT/include/mkl.h ]] || { echo "ERROR: MKLROOT/include/mkl.h not found on $(hostname) (MKLROOT=$MKLROOT)"; exit 5; }
[[ -f $CPU_DEPS/mumps/include/dmumps_c.h ]] || { echo "ERROR: dmumps_c.h not found under CPU_DEPS=$CPU_DEPS"; exit 5; }
fill_template "$CPU_MAKEFILE_INC" "$W/Makefile.inc" || exit 5
jobs=$(nproc)
for cs in pellet aug_spi rmp; do
  cfg=$(case_field "$cs" config); model=$(case_field "$cs" model)
  for variant in upstream export; do
    d=$W/src-$cs-$variant; mkdir -p "$d"
    git -C "$JOREK_GIT" archive "$JOREK_REV" | tar -C "$d" -xf - || { echo "ERROR: git archive $JOREK_REV failed in $JOREK_GIT"; exit 5; }
    cd "$d"
    [[ $variant == export ]] && { python3 "$BENCH/src/patch_export.py" solvers/mod_mumps.f90 || exit 5; }
    cp "$W/Makefile.inc" Makefile.inc
    ./util/config.sh $cfg > config.log 2>&1 || { cat config.log; exit 5; }
    make -j"$jobs" > make.log 2>&1 || { grep -n -i error make.log | head -20; tail -20 make.log; exit 5; }
    copy_file "jorek_model$model" "$BIN/jorek_mumps_${variant}_$cs"; chmod +x "$BIN/jorek_mumps_${variant}_$cs"
    echo "BUILT jorek_mumps_${variant}_$cs ($cfg)"
  done
done
ln -sfn jorek_mumps_upstream_pellet "$BIN/jorek_mumps_upstream_tear"
ln -sfn jorek_mumps_export_pellet "$BIN/jorek_mumps_export_tear"
cd "$W"
gcc -O2 -o "$BIN/coo2csr" "$BENCH/src/coo2csr.c" || exit 6
mpicc -O2 -fopenmp -I"$CPU_DEPS/mumps/include" "$BENCH/src/mumps_drv.c" -o "$BIN/mumps_drv" \
  -L"$CPU_DEPS/mumps/lib" -ldmumps -lmumps_common -lpord -L"$METIS/lib" -lmetis -Wl,-rpath,"$METIS/lib" \
  -L"$MKLROOT/lib" -Wl,-rpath,"$MKLROOT/lib" -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 -lmkl_$MKL_INTERFACE -lmkl_gnu_thread -lmkl_core \
  -lgfortran -lmpifort -lgomp -lpthread -lm -ldl || exit 6
gcc -O2 -fopenmp -I"$MKLROOT/include" "$BENCH/src/pardiso_drv.c" -o "$BIN/pardiso_drv" \
  -L"$MKLROOT/lib" -Wl,-rpath,"$MKLROOT/lib" -lmkl_$MKL_INTERFACE -lmkl_gnu_thread -lmkl_core -lgomp -lpthread -lm -ldl || exit 6
ls -la "$BIN"
echo BUILD_CPU_OK
