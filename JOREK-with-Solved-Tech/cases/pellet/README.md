# Pellet injection

[English](README.md) | [简体中文](README.zh-CN.md)

Reduced MHD with parallel flow (model 303) inside the actual ASDEX Upgrade boundary, with a frozen fuel pellet injected into the plasma. The figure shows the density and the n = 1 density perturbation after the first step.

![Pellet injection](field.png)

## Model parameters

| Item | Value |
|---|---|
| Model | 303 |
| Geometry | ASDEX Upgrade |
| Poloidal grid | 85 × 136 |
| Toroidal harmonics | n = 0, 1 |
| Block 1, rows / nonzeros | 123,858 / 30,781,310 |
| Block 2, rows / nonzeros | 247,716 / 123,125,240 |
| Time steps | 5 |
| MPI processes | 2 |
| GMRES iterations | 3, 13, 13, 5, 6 |
| PanguLU calls, full / refactor | 2 / 2 |

## Files

- [JOREK input](input/input): namelist read from standard input.
- [Starting state](input/start.h5): equilibrium on the refined grid, copied to `jorek_restart.h5` at run time.
- [Case file](case.json): compile-time configuration, file hashes, solver settings, and reference values.
- Source: JOREK regression test [pellet_303_aug](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/pellet_303_aug).

## Run

After building and configuring the environment as described in the [build instructions](../../docs/BUILD-AND-RUN.md), run from `JOREK-with-Solved-Tech/`:

```bash
tools/build-jorek.sh pellet
mkdir -p _work/runs
python3 tools/run_case.py pellet --output _work/runs/pellet
```

The adapter uses L0 ordering and L2 structural reuse; when the block structure is unchanged it refreshes the coefficients and refactorizes. See [Examples](../../docs/CASES.md) for the physical setup and [Checking a calculation](../../docs/VALIDATION.md) for the checks.
