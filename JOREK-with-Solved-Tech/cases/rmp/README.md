# Resonant magnetic perturbation

[English](README.md) | [简体中文](README.zh-CN.md)

Model 303 in JET geometry with toroidal periodicity 3. An n = 3 external magnetic perturbation from the JET coils is applied at the computational boundary. With `tstep = 5` this starting state diverges at step 4 with both MUMPS and PanguLU, independent of the solver, so the example runs three steps.

![Resonant magnetic perturbation](field.png)

## Model parameters

| Item | Value |
|---|---|
| Model | 303 |
| Geometry | JET |
| Toroidal harmonics | n = 0, 3 |
| Block 1, rows / nonzeros | 124,299 / 31,022,047 |
| Block 2, rows / nonzeros | 248,598 / 124,088,188 |
| Time steps | 3 |
| MPI processes | 2 |
| GMRES iterations | 1, 1, 2 |
| PanguLU calls, full / refactor | 2 / 4 |

## Files

- [JOREK input](input/input): namelist read from standard input.
- [Starting state](input/start.h5): equilibrium on the refined grid, copied to `jorek_restart.h5` at run time.
- Coil perturbation (`RMP_psi_cos_JET_N3.txt`, `RMP_psi_sin_JET_N3.txt`) and its ramp start time (`RMP_start_time.dat`).
- [Case file](case.json): compile-time configuration, file hashes, solver settings, and reference values.
- Source: JOREK regression test [rmp_single_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/rmp_single_303).

## Run

After building and configuring the environment as described in the [build instructions](../../docs/BUILD-AND-RUN.md), run from `JOREK-with-Solved-Tech/`:

```bash
tools/build-jorek.sh rmp
mkdir -p _work/runs
python3 tools/run_case.py rmp --output _work/runs/rmp
```

The adapter uses L0 ordering and L2 structural reuse; when the block structure is unchanged it refreshes the coefficients and refactorizes. See [Examples](../../docs/CASES.md) for the physical setup and [Checking a calculation](../../docs/VALIDATION.md) for the checks.
