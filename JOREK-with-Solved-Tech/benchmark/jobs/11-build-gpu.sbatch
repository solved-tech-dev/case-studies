#!/bin/bash
#SBATCH --job-name=bench-build-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=00:20:00
# GPU toolchain node (no GPU is used): the four JOREK + PanguLU executables
# with tools/build-jorek.sh (JOREK eaf299a6 + patches/jorek-pangulu.patch), and
# the standalone drivers pangulu_drv (PanguLU 26.48, CUDA 13) and cudss_drv
# (cuDSS 1.0.0, CUDA 12).
source "$BENCH/jobs/common.sh"
work_dir build-gpu
banner build-gpu
src=$W/jorek; mkdir -p "$src"
git -C "$JOREK_GIT" archive "$JOREK_REV" | tar -C "$src" -xf - || { echo "ERROR: git archive $JOREK_REV failed in $JOREK_GIT"; exit 5; }
(cd "$src" && git apply "$ROOT/patches/jorek-pangulu.patch") || { echo "ERROR: patches/jorek-pangulu.patch does not apply to $JOREK_REV"; exit 5; }
fill_template "$GPU_MAKEFILE_INC" "$W/Makefile.inc" || exit 5
export JOREK_SRC=$src JOREK_MAKEFILE_INC=$W/Makefile.inc PANGULU_ROOT CUDA_ROOT=$CUDA13
export BUILD_JOBS=${SLURM_CPUS_PER_TASK:-$(nproc)} BUILD_WORK=$W/build
export PATH=$CUDA13/bin:$PATH LD_LIBRARY_PATH=$PANGULU_ROOT/lib:$CUDA13/lib64
for cs in $CASES_ALL; do
  "$ROOT/tools/build-jorek.sh" "$cs" > "$W/build-$cs.log" 2>&1 || { tail -40 "$W/build-$cs.log"; echo "ERROR: tools/build-jorek.sh $cs failed"; exit 5; }
  copy_file "$ROOT/_work/build/jorek_$cs" "$BIN/jorek_pangulu_$cs"; chmod +x "$BIN/jorek_pangulu_$cs"
  echo "BUILT jorek_pangulu_$cs"
  ldd "$BIN/jorek_pangulu_$cs" | grep -E 'pangulu|cudart|cusparse|not found'
done
cd "$W"
"$CUDA13/bin/nvcc" -ccbin "$GPU_CC" -cudart shared -O2 -Xcompiler -fopenmp -DP48 -I"$BENCH/src" -I"$PANGULU_ROOT/include" \
  "$BENCH/src/pangulu_drv.c" -o "$BIN/pangulu_drv" -L"$PANGULU_ROOT/lib" -L"$CUDA13/lib64" \
  -Xlinker -rpath,"$PANGULU_ROOT/lib:$CUDA13/lib64" -Xlinker --disable-new-dtags -lpangulu -lcublas -lcublasLt -ldl -lm || exit 6
cudss_lib=$CUDSS/lib; [[ -e $cudss_lib/libcudss.so ]] || { mkdir -p "$W/cudss"; ln -sf "$cudss_lib/libcudss.so.1" "$W/cudss/libcudss.so"; cudss_link=$W/cudss; }
"$CUDA12/bin/nvcc" -O2 -Xcompiler -fopenmp -I"$BENCH/src" -I"$CUDSS/include" "$BENCH/src/cudss_drv.c" -o "$BIN/cudss_drv" \
  -L"${cudss_link:-$cudss_lib}" -L"$CUDA12/lib64" -Xlinker -rpath,"$cudss_lib" -Xlinker -rpath-link,"$CUDA12/lib64" -lcudss -ldl -lm || exit 6
ls -la "$BIN"
echo BUILD_GPU_OK
