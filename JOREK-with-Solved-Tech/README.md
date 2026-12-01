# JOREK + PanguLU

[English](README.md) | [简体中文](README.zh-CN.md)

Run four JOREK nonlinear MHD examples with PanguLU: **pellet injection, shattered pellet injection, resonant magnetic perturbation, and tearing mode**.

The integration connects JOREK to PanguLU at the preconditioner of its implicit time stepping. JOREK handles the finite element discretization, matrix assembly, the outer GMRES iteration, the equilibrium solve, and its native output; the adapter passes each toroidal-harmonic block of the preconditioner to PanguLU for factorization and returns the block solutions to GMRES.

PanguLU is a solver product from 解得科技. To purchase PanguLU and obtain a license, visit the [company website](https://solved-tech.com/). The PanguLU SDK and license are installed separately.

The adapter, project tools, and documentation authored by 解得科技 use [AGPL-3.0-only](LICENSE). JOREK and the examples derived from its regression tests retain their copyright and license; see [License notice](LICENSE-NOTICE.md).

## Documentation

- [Build and run](docs/BUILD-AND-RUN.md): dependencies, compilation, and example commands.
- [Integration](docs/INTEGRATION.md): solver entry points, data flow, and structural reuse.
- [Examples](docs/CASES.md): physical models and preconditioner block sizes.
- [Checking a calculation](docs/VALIDATION.md): reference values and run checks.
- [Reproducing the performance comparison](docs/BENCHMARK.md): raw data, one-command rerun, figures.
- [Upstream sources](provenance/README.md): JOREK revision and example origins.
- [License notice](LICENSE-NOTICE.md).

## Directory layout

```text
adapter/                Fortran module and C adapter between JOREK and PanguLU
patches/                Patch to the JOREK build files and solver module
cases/<case>/input/     JOREK input, starting state, and data files
cases/<case>/case.json  Build configuration, file hashes, and reference values
provenance/             JOREK revision and example origins
licenses/               JOREK license texts
tools/                  Build, run, and validation tools
benchmark/              Performance comparison: baseline drivers, measurement jobs, raw data, summary and figures
docs/                   English and Chinese documentation
```

## Quick start

From the `case-studies` repository root, enter `JOREK-with-Solved-Tech/` and follow the [build instructions](docs/BUILD-AND-RUN.md). Once the executables and runtime environment are configured:

```bash
mkdir -p _work/runs
python3 tools/run_case.py pellet --output _work/runs/pellet
```

Replace `pellet` with `aug_spi`, `rmp`, or `tear` to run another example. Logs, JOREK output, and the validation result are written to the selected output directory.

The performance comparison can be recomputed and plotted from the raw logs in the repository (`benchmark/plot.sh`) or rerun with one command where PanguLU is licensed (`benchmark/run.sh`); see [Reproducing the performance comparison](docs/BENCHMARK.md).

## Supported configuration

The examples run on Linux with two MPI processes sharing one NVIDIA GPU, one process per toroidal-harmonic family, eight OpenMP threads per process, and real double-precision systems. The adapter uses PanguLU 26.48 with CUDA 13, L0 ordering, and L2 structural reuse. When the sparsity structure of a block is unchanged, the adapter refreshes the coefficients on the GPU and performs numerical refactorization. The equilibrium solve at start-up remains on MUMPS.

The four examples cover reduced MHD with parallel flow (model 303) in ASDEX Upgrade, JET, and circular geometries, and a model with neutrals and separate ion and electron temperatures (model 600). See the example descriptions for the physical setup of each model.
