# Checking a calculation

[English](VALIDATION.md) | [简体中文](VALIDATION.zh-CN.md) · [Home](../README.md)

`tools/run_case.py` checks the run after JOREK exits and writes `validation.json`. The checks use the current `application.log` and the reference values in `cases/<case>/case.json`; `tools/validate.py` applies the same checks to an existing run directory.

The application reports timings as diagnostics. Times are not correctness criteria, and the checker does not evaluate them.

## Run checks

| Check | Condition |
|---|---|
| Input files | SHA-256 of every file in `cases/<case>/input/` matches `case.json` |
| Completed steps | Number of `time step` records equals the reference |
| GMRES iterations | `Number of iterations` of every step within one of the reference |
| Preconditioner blocks | Set of `full factor n=… nnz=…` block sizes equals the reference |
| PanguLU calls | Counts of full factorizations and refactorizations equal the reference |

| Example | Steps | GMRES iterations per step | PanguLU calls, full / refactor |
|---|---:|---|---|
| pellet | 5 | 3, 13, 13, 5, 6 | 2 / 2 |
| aug_spi | 5 | 2, 5, 6, 6, 6 | 2 / 0 |
| rmp | 3 | 1, 1, 2 | 2 / 4 |
| tear | 5 | 2, 3, 3, 3, 3 | 2 / 0 |

## Relation to MUMPS

The outer GMRES iteration converges to JOREK's tolerance whichever solver factorizes the preconditioner, so the iteration count measures preconditioner quality. With MUMPS the same inputs need 3, 13, 13, 5, 6 (pellet), 1, 5, 6, 6, 6 (aug_spi), 1, 1, 2 (rmp), and 1, 3, 3, 3, 3 (tear) iterations: identical in 16 of 18 steps and one more in the first step of aug_spi and tear. The one-iteration tolerance allows for this difference and for floating-point variation between runs.

## Output files

Inspect `application-exit.json`, `validation.json`, and `application.log` in the run directory. Keep the application log and JOREK output files when investigating a failure. Commands are in [Build and run](BUILD-AND-RUN.md); the solver data flow is described in [Integration](INTEGRATION.md).
