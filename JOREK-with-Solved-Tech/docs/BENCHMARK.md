# Reproducing the performance comparison

[English](BENCHMARK.md) | [简体中文](BENCHMARK.zh-CN.md) · [Home](../README.md)

`benchmark/` holds everything needed to reproduce the performance comparison: drivers for the baseline solvers, build and measurement jobs, the raw logs of every round, and the scripts that summarize them and draw the figures. Without hardware, recompute every number and redraw the figures from the raw data in the repository. With a PanguLU-licensed GPU and a CPU baseline node, one command reruns everything from the build onward.

## 1. What is compared

| Item | Content |
|---|---|
| Matrices | The largest preconditioner block of the first time step of each example: order 180,000–250,000, 115–124 million nonzeros |
| Standalone | MUMPS and MKL PARDISO (CPU baseline node), cuDSS and PanguLU (GPU) read the same CSR file; first factorization (analysis + factorization + one solve) and refactorization (same pattern + one solve) |
| In JOREK | Unmodified JOREK with MUMPS (CPU baseline node) and JOREK with PanguLU (GPU) advance the same input for the same steps; factorization time per step and GMRES iterations |
| Simulation | Field plots written by the PanguLU runs |

## 2. Baseline settings

Every baseline runs as published upstream, with the solver library's defaults; nothing is tuned for these matrices:

| Solver | Version | Settings |
|---|---|---|
| MUMPS in JOREK | JOREK `eaf299a6`, MUMPS 5.9.1 | No patch; same input as the PanguLU run; MUMPS parameters exactly as JOREK sets them |
| MUMPS (standalone) | 5.9.1 | Library defaults: unsymmetric matrix, working host, centralized input; no ICNTL changed |
| MKL PARDISO | oneMKL 2026.2 | The defaults `pardisoinit` sets for a real unsymmetric matrix (mtype=11); the matrix is made one-based in memory so no iparm changes; MKL's default thread count |
| cuDSS | 1.0.0 | Default configuration |
| PanguLU | 26.48 | Example settings: reordering L0, reuse L2; also with three steps of host iterative refinement |

The reference environment installs oneMKL 2026.2 from Intel's PyPI wheels (`MKL_PIP_VERSION`), which carry the `mkl_intel_lp64` interface layer only; MUMPS, ScaLAPACK and JOREK are linked with it (`MKL_INTERFACE=intel_lp64`). For the real double-precision routines used here it behaves like `mkl_gf_lp64`.

The run layout is a deployment choice, not a solver parameter: MUMPS uses 16 MPI ranks × 4 threads on the CPU baseline node (`CPU_RANKS` × `CPU_THREADS`), PARDISO and cuDSS use their default thread counts, and JOREK with PanguLU uses two ranks × 8 threads sharing one GPU.

Two notes:

- JOREK's `solvers/mod_mumps.f90` sets ICNTL(7) from a member that is never assigned, so the `mumps_ordering` input has no effect and MUMPS always uses AMD. The baseline keeps this, because it is how unmodified JOREK runs.
- The standalone matrices are written by a JOREK build with an export hook (`benchmark/src/patch_export.py`, active only when `JOREK_EXPORT_DIR` is set). That build only exports; the in-JOREK MUMPS baseline uses unmodified JOREK.

To study other settings, set `MUMPS_ICNTL` (e.g. `"7=5,14=50"`) or `PARDISO_IPARM` (e.g. `"2=3,8=0"`, one-based as in the MKL documentation) before the CPU solver job. Overrides are written to the logs and the summary, so they cannot be mistaken for default results.

## 3. Without hardware: recompute and plot from the raw data

```bash
pip install matplotlib        # for the performance figures; h5py for the simulation figures
benchmark/plot.sh
```

The script reads the raw logs in `benchmark/data/round*/`, takes the median of the rounds for every value, and writes `_work/benchmark/report/numbers.json`, `check.md`, and `figures/perf_*.png`. The simulation figures need the HDF5 files of a JOREK run, which are not distributed; `cases/<case>/field.png` shows each field.

## 4. With hardware: one command

Requirements:

- one NVIDIA GPU with 40 GB of memory and a PanguLU 26.48 license valid for it;
- a CPU baseline node (reference: dual Xeon Max 9462, 64 cores) with MPI, METIS, and Intel MKL; HDF5 1.14.6 and MUMPS 5.9.1 are built from the official source releases when the site file points to an empty directory (sources are downloaded and checked by SHA-256);
- an environment that builds unmodified JOREK, see [Build and run](BUILD-AND-RUN.md);
- Slurm by default; `--local` runs all jobs in order on one machine that has both the CPU libraries and the GPU.

Copy `benchmark/site.env.example`, fill in the dependency paths and Slurm partitions, then:

```bash
benchmark/run.sh --site my-site.env --check     # check the site only
benchmark/run.sh --site my-site.env             # build, export, measure 3 rounds, summarize, plot
```

The reference cluster uses `benchmark/sites/ssslab.env`. `run.sh` first checks that the license stays valid for the whole run, every dependency path, the input hashes, the JOREK revision and patches, free storage, and the Slurm partitions. It explains each problem and how to fix it, and submits nothing until all checks pass. Then it submits, with dependencies:

| Job | Node | Content |
|---|---|---|
| `05-build-deps-cpu` | CPU | HDF5 and MUMPS for the CPU node (MKL ScaLAPACK, METIS and PORD), only when missing under `CPU_DEPS` |
| `06-build-deps-gpu` | GPU toolchain | HDF5 and MUMPS for the GPU build (ScaLAPACK, OpenBLAS, PORD), only when missing under `GPU_HDF5`, `GPU_MUMPS` |
| `10-build-cpu` | CPU | Unmodified JOREK, JOREK with the export hook, `mumps_drv`, `pardiso_drv`, `coo2csr` |
| `11-build-gpu` | GPU toolchain | The four JOREK + PanguLU executables (`tools/build-jorek.sh`), `pangulu_drv`, `cudss_drv` |
| `20-export` | CPU | One time step per example; the largest block becomes `$MATS/<case>.csr` |
| `30-cpu-solvers` | CPU | MUMPS (best of 3), PARDISO (best of 2) |
| `31-gpu-solvers` | GPU | PanguLU (without and with 3 refinement steps), cuDSS; best of 2 each |
| `40-e2e-mumps` | CPU | Unmodified JOREK with MUMPS |
| `41-e2e-pangulu` | GPU | JOREK with PanguLU (`tools/run_case.py`, including the check), as two jobs |
| `50-collect` | CPU | Summary of all rounds in `$WORK/report/` |

The measurement jobs (30, 31, 40, 41) repeat for `--rounds` rounds, three by default. One round takes about 35 minutes of machine time on the reference cluster, plus queueing.

| Option | Purpose |
|---|---|
| `--site FILE` | Site file |
| `--rounds N` | Number of measurement rounds (default 3) |
| `--cases "pellet rmp"` | Run some examples only |
| `--skip-build`, `--skip-export` | Reuse existing executables or exported matrices |
| `--work DIR` | Output directory (default `_work/benchmark`; existing results are never overwritten) |
| `--local` | Run every job here, in order, without Slurm |
| `--dry-run` | Print the jobs that would be submitted |
| `--check` | Check the site only |
| `--diagnose` | Show the final state of the last jobs and scan their logs for known errors |

Results go to `$WORK/report/`: `check.md` is the item-by-item table, `numbers.json` holds the medians, the raw values of every round, and how many rounds contributed, and `figures/` holds the figures. Where the cluster has no matplotlib only the numbers are written; copy `numbers.json` and the `round*/` directories elsewhere and run `benchmark/plot.sh --output DIR round1 round2 round3`.

## 5. Timing

- **Standalone**: solver time only, without file reading, format conversion, or upload to the GPU; the GPU synchronizes after each phase. Each phase is the best of its repetitions within a round.
- **In JOREK**: per time step, the maximum `Elapsed time analysis` over the ranks plus the maximum `Elapsed time factorize`, i.e. the factorization of the largest block on the critical path. First factorization compares step 1 of the four examples; refactorization compares pellet step 4 and RMP steps 2 and 3.
- **Rounds**: values are taken per round as above, then the median over rounds; GMRES iterations come from the first round, with a flag that says whether all rounds agree. Ratios are recomputed from the medians.

The CPU nodes of the reference cluster are occasionally 25–40% slower overall, and the same executable runs normally a day later; this is why three rounds and the median are the default. A single round a few percent away from the published numbers is normal variation.

## 6. Reference results

Reference environment: dual Xeon Max 9462 (64 cores) and A100 PCIe 40GB, median of three rounds, raw logs in `benchmark/data/`.

Standalone (seconds, first / refactorization):

| Example | MUMPS | PARDISO | cuDSS | PanguLU | PanguLU+IR3 |
|---|---|---|---|---|---|
| Pellet | 8.75 / 6.15 | 15.07 / 5.96 | 9.03 / 0.68 | 1.04 / 0.48 | 1.26 / 0.69 |
| SPI | 7.47 / 4.96 | 14.44 / 4.80 | 7.60 / 0.57 | 0.90 / 0.39 | 1.10 / 0.58 |
| RMP | 6.59 / 4.04 | 17.26 / 3.98 | 9.48 / 0.64 | 0.89 / 0.36 | 1.07 / 0.55 |
| Tearing | 7.13 / 4.53 | 8.90 / 4.82 | 7.27 / 0.67 | 0.97 / 0.43 | 1.18 / 0.63 |

Preconditioner factorization in JOREK (seconds):

| Step | Unmodified JOREK + MUMPS | JOREK+PanguLU | Ratio |
|---|---|---|---|
| Pellet step 1 | 13.67 | 2.57 | 5.33 |
| SPI step 1 | 12.72 | 2.31 | 5.51 |
| RMP step 1 | 20.51 | 2.41 | 8.52 |
| Tearing step 1 | 17.82 | 2.52 | 7.08 |
| Pellet step 4 (refactorization) | 10.14 | 0.73 | 13.83 |
| RMP step 2 (refactorization) | 17.08 | 0.62 | 27.36 |
| RMP step 3 (refactorization) | 17.09 | 0.63 | 27.22 |

Ratios of each baseline to PanguLU from the medians above:

- Standalone first: MUMPS/PanguLU 7.35–8.45×, PARDISO/PanguLU 9.17–19.40×, cuDSS/PanguLU 7.48–10.65×; with 3 refinement steps on PanguLU, MUMPS/PanguLU 6.15–7.35×.
- Standalone refactorization: MUMPS/PanguLU 10.63–12.92×.
- In JOREK: first factorization 5.33–8.52×, refactorization 13.83–27.36×; GMRES iterations equal to MUMPS in 14 of 18 compared steps.

These are exactly the numbers of the PanguLU 26.48 JOREK article (default-baseline edition): figures 2/4/6/8, figure 9, and the ratios in its text were all produced from these three rounds. `benchmark/tools/reference.json` records the published values, and `check.md` from `benchmark/plot.sh` compares a rerun with them item by item. An earlier edition of the article ran MUMPS with METIS ordering and distributed input and PARDISO with tuned parameters, so its MUMPS and PARDISO times were lower and its ratios smaller; this repository reproduces the default-baseline edition only. In the four first steps inside JOREK, MUMPS needs one GMRES iteration fewer than PanguLU; all other steps agree.

## 7. Troubleshooting

`run.sh --check` explains problems before anything is submitted. When a job fails, the end of its log lists the known problems it matched and what to do; `benchmark/run.sh --site FILE --diagnose` does the same at any time. Recognized problems include:

| Symptom | Cause and fix |
|---|---|
| `PanguLU ... failed with status 4`, nonzero `license_status` | License expired, wrong path, or issued for another GPU; `--check` prints the expiry time and GPU serial |
| `GLIBC_x.yy not found` | Built on a newer system; build on the node type that runs it and keep newer gcc runtimes out of `LD_LIBRARY_PATH` |
| `error while loading shared libraries` | Missing runtime path; add it to `GPU_RUNTIME_LIBS` or `CPU_RUNTIME_LIBS` in the site file |
| `CUDA driver version is insufficient` | Driver too old; PanguLU 26.48 needs a CUDA 13 driver (580 or newer) |
| `no CUDA-capable device` | The job has no GPU; check `SLURM_GPU` and do not set `CUDA_VISIBLE_DEVICES` yourself |
| MUMPS `INFOG(1)=-9` and similar | Default workspace too small; the baseline keeps defaults on purpose; rerun with `MUMPS_ICNTL="14=50"` and report the override |
| `.csr is missing`, `NO_EXPORT` | The export failed; see `export/<case>/run.log`, and check that `MATS` is writable with about 6 GB free |
| `differs from the reference`, Git LFS pointer | Incomplete inputs; `git lfs pull` or check out again |
| `patch does not apply` | JOREK is not at `eaf299a6` |
| `could not download ... SHA-256` | The login node cannot download the HDF5 or MUMPS sources; download `hdf5-1.14.6.tar.gz` and `MUMPS_5.9.1.tar.gz` elsewhere and put them into `DEPS_SRC` of the site file |
| `HDF5 build failed`, `MUMPS build failed` | A dependency failed to build; the end of its build output is in the log. Check the compiler wrappers of `MPI_HOME`, and `SCALAPACK_HOME`, `OPENBLAS_HOME` (GPU side) or `MKLROOT`, `METIS` (CPU side); remove the half-built directory and rerun |
| `could not install oneMKL` | Installing oneMKL from PyPI failed; check that the login node reaches pypi.org, or point `MKLROOT` to an installed MKL and remove `MKL_PIP_VERSION` |
| Slurm `Invalid qos`, unknown partition | Fix `QOS` and the `SLURM_*` options in the site file |

## 8. Publishing your own data

Copy rounds into the `benchmark/data/` layout (text logs only, user names in paths replaced with placeholders):

```bash
python3 benchmark/tools/publish_data.py --dest benchmark/data --scrub $USER _work/benchmark/round1 _work/benchmark/round2 _work/benchmark/round3
```

## 9. Layout

```text
benchmark/run.sh            one command: site check, submission with dependencies, summary
benchmark/plot.sh           numbers and figures from raw logs, no GPU needed
benchmark/site.env.example  site file template
benchmark/sites/            site file and Makefile.inc templates of the reference cluster
benchmark/jobs/             job scripts (Slurm or --local)
benchmark/src/              standalone drivers, matrix conversion, JOREK export hook
benchmark/tools/            summary, figures, site check, error scan, data publication
benchmark/data/round*/      raw logs of the reference rounds
```
