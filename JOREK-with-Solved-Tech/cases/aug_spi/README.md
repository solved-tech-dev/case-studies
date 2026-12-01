# Shattered pellet injection

[English](README.md) | [简体中文](README.zh-CN.md)

Model 600 with neutrals and separate ion and electron temperatures in ASDEX Upgrade geometry, with shattered pellet fragments. The figure shows the electron temperature and the neutral density near the divertor after the first step.

![Shattered pellet injection](field.png)

## Model parameters

| Item | Value |
|---|---|
| Model | 600 |
| Geometry | ASDEX Upgrade |
| Poloidal grid | 94 × 169 |
| Toroidal harmonics | n = 0, 1 |
| Block 1, rows / nonzeros | 90,810 / 28,851,390 |
| Block 2, rows / nonzeros | 181,620 / 115,405,560 |
| Time steps | 5 |
| MPI processes | 2 |
| GMRES iterations | 2, 5, 6, 6, 6 |
| PanguLU calls, full / refactor | 2 / 0 |

## Files

- [JOREK input](input/input): namelist read from standard input.
- [Starting state](input/start.h5): equilibrium on the refined grid, copied to `jorek_restart.h5` at run time.
- Profile and transport tables (`rho.dat`, `t.dat`, `ffp.dat`, `dperp.dat`, `zkperp.dat`) and atomic data (`*89_ar.dat`) read by the model.
- [Case file](case.json): compile-time configuration, file hashes, solver settings, and reference values.
- Source: JOREK regression test [AUGSPI_600_vpar_TiTe_rhon](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon).

## Run

After building and configuring the environment as described in the [build instructions](../../docs/BUILD-AND-RUN.md), run from `JOREK-with-Solved-Tech/`:

```bash
tools/build-jorek.sh aug_spi
mkdir -p _work/runs
python3 tools/run_case.py aug_spi --output _work/runs/aug_spi
```

The adapter uses L0 ordering and L2 structural reuse; when the block structure is unchanged it refreshes the coefficients and refactorizes. See [Examples](../../docs/CASES.md) for the physical setup and [Checking a calculation](../../docs/VALIDATION.md) for the checks.
