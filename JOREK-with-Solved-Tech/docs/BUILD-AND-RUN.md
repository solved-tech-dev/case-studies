# Build and run

[English](BUILD-AND-RUN.md) | [简体中文](BUILD-AND-RUN.zh-CN.md) · [Home](../README.md)

Run the following commands from `JOREK-with-Solved-Tech/`. On a cluster, request a GPU compute allocation before running the examples.

## 1. Dependencies

| Component | Requirement |
|---|---|
| Platform | Linux x86_64 |
| Build tools | GNU or Intel Fortran and C compilers with OpenMP, GNU Make, Git, Python 3 |
| MPI | An MPI library supported by JOREK |
| JOREK libraries | MUMPS (real double precision), ScaLAPACK, BLAS/LAPACK, HDF5, FFTW |
| PanguLU | 26.48 for CUDA 13, including SDK headers and shared libraries |
| GPU runtime | A matching NVIDIA driver and CUDA 13 runtime and headers, including cuSPARSE |

The reference configuration is one A100 PCIe 40GB GPU, two MPI processes with eight CPU cores each, and 100GiB of host memory. MUMPS remains a build dependency because JOREK solves the equilibrium with it.

To purchase PanguLU and obtain a license, visit the [company website](https://solved-tech.com/). Install the SDK and license separately and check the interface versions above.

## 2. Prepare the JOREK source

Clone JOREK into a sibling directory, check out the tested revision, and apply the patch:

```bash
git clone https://github.com/iterorganization/JOREK.git ../JOREK-eaf299a
export JOREK_SRC="$(cd ../JOREK-eaf299a && pwd)"
git -C "$JOREK_SRC" checkout eaf299a66774dc6af66a86c9fad6b369cc43a459
git -C "$JOREK_SRC" apply --check "$PWD/patches/jorek-pangulu.patch"
git -C "$JOREK_SRC" apply "$PWD/patches/jorek-pangulu.patch"
```

The patch adds the `USE_PANGULU` build switch and link flags and the PanguLU branches in `solvers/mod_mumps.f90`. See [Integration](INTEGRATION.md).

## 3. Build one executable per example

First write a `Makefile.inc` that builds unmodified JOREK on your system, following the JOREK documentation (templates are in `Make.inc/`), with working MPI, MUMPS, HDF5, and FFTW paths. Then:

```bash
export PANGULU_ROOT=/path/to/external/pangulu-26.48
export CUDA_ROOT=/path/to/external/cuda-13
export JOREK_MAKEFILE_INC=/path/to/your/Makefile.inc
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$CUDA_ROOT/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
for case in pellet aug_spi rmp tear; do tools/build-jorek.sh "$case"; done
```

JOREK fixes the physics model and the toroidal harmonics at compile time, so each example gets its own source copy and executable `_work/build/jorek_<case>`. The script copies the adapter into `solvers/`, copies your `Makefile.inc` and appends `USE_MUMPS = 1`, `USE_PANGULU = 1`, `PANGULU_ROOT`, and `CUDA_ROOT`, then runs `util/config.sh` with the `config` string from `cases/<case>/case.json`.

| Variable | Purpose |
|---|---|
| `JOREK_SRC` | Patched JOREK checkout |
| `JOREK_MAKEFILE_INC` | `Makefile.inc` that builds unmodified JOREK |
| `PANGULU_ROOT` | Directory containing `include/pangulu.h` and the PanguLU libraries in `lib/` |
| `CUDA_ROOT` | CUDA directory with `include/` and `lib64/` (default `/usr/local/cuda`) |
| `BUILD_JOBS` | Parallel make jobs (default 4) |
| `BUILD_WORK` | Directory for the per-example source copies (default `_work/build`) |

Set `BUILD_WORK` to a node-local disk when this directory sits on a network file system; compiling JOREK on NFS can be ten times slower. JOREK's code generator links against the same libraries, so keep `LD_LIBRARY_PATH` set during the build. The link passes `--allow-shlib-undefined` for login nodes without the NVIDIA driver libraries; the libraries must resolve on the compute node. Check `ldd _work/build/jorek_pellet` before running. The build log is `make.log` in the source copy.

## 4. Configure the runtime environment

Set the license location and the runtime library search path:

```bash
export PANGULU_LICENSE_PATHS=/path/to/your/authorized-license.key
export LD_LIBRARY_PATH=$PANGULU_ROOT/lib:$CUDA_ROOT/lib64:/path/to/external/runtime-libraries:$LD_LIBRARY_PATH
```

The license must be valid for the selected GPU. MPI, HDF5, MUMPS, and the Fortran runtime may need additional paths.

## 5. Run the examples

```bash
mkdir -p _work/runs
python3 tools/run_case.py pellet  --output _work/runs/pellet
python3 tools/run_case.py aug_spi --output _work/runs/aug_spi
python3 tools/run_case.py rmp     --output _work/runs/rmp
python3 tools/run_case.py tear    --output _work/runs/tear
```

| Option | Purpose |
|---|---|
| `--output` | New run directory; it must not exist |
| `--binary` | JOREK executable (default `_work/build/jorek_<case>`) |
| `--mpirun` | MPI launcher, e.g. `srun` or `"mpirun -s all"` (default `mpirun`) |

The runner checks the SHA-256 of the input files, copies them into the run directory, renames `start.h5` to `jorek_restart.h5`, starts JOREK with two MPI processes and `input` on standard input, and checks the result. Unless already set, it uses `OMP_NUM_THREADS=8`, `PANGULU_REORDERING_METHOD=L0`, and `PANGULU_REUSE_LEVEL=L2`. On the reference A100 each example takes two to five minutes. Run the examples one at a time on a dedicated GPU, and use a new output directory for each run.

### Output files

| File | Content |
|---|---|
| `input`, `jorek_restart.h5`, data files | Inputs used by JOREK |
| `application.log` | JOREK standard output and the adapter's `PANGULU bridge:` records |
| `application-exit.json` | Launch command and exit status |
| `jorek*.h5` | JOREK restart and output files written during the run |
| `validation.json` | Steps, GMRES iterations, block sizes, PanguLU call counts, and status |

To check an existing run directory again, use `python3 tools/validate.py <case> <run-directory>`. See [Checking a calculation](VALIDATION.md).
