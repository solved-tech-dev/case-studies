# Tearing mode

[English](README.md) | [简体中文](README.zh-CN.md)

Model 303 in a large-aspect-ratio circular plasma (R/a = 10) with the q = 2 surface near mid-radius. The figure shows the toroidal current density and the safety-factor profile.

![Tearing mode](field.png)

## Model parameters

| Item | Value |
|---|---|
| Model | 303 |
| Geometry | Circular, R/a = 10 |
| Toroidal harmonics | n = 0, 1 |
| Block 1, rows / nonzeros | 123,193 / 30,855,643 |
| Block 2, rows / nonzeros | 246,386 / 123,422,572 |
| Time steps | 5 |
| MPI processes | 2 |
| GMRES iterations | 2, 3, 3, 3, 3 |
| PanguLU calls, full / refactor | 2 / 0 |

## Files

- [JOREK input](input/input): namelist read from standard input.
- [Starting state](input/start.h5): equilibrium on the refined grid, copied to `jorek_restart.h5` at run time.
- [Case file](case.json): compile-time configuration, file hashes, solver settings, and reference values.
- Source: JOREK regression test [tear_circ_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/tear_circ_303).

## Run

After building and configuring the environment as described in the [build instructions](../../docs/BUILD-AND-RUN.md), run from `JOREK-with-Solved-Tech/`:

```bash
tools/build-jorek.sh tear
mkdir -p _work/runs
python3 tools/run_case.py tear --output _work/runs/tear
```

The adapter uses L0 ordering and L2 structural reuse; when the block structure is unchanged it refreshes the coefficients and refactorizes. See [Examples](../../docs/CASES.md) for the physical setup and [Checking a calculation](../../docs/VALIDATION.md) for the checks.
