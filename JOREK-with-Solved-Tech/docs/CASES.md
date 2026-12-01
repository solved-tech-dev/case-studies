# Examples

[English](CASES.md) | [简体中文](CASES.zh-CN.md) · [Home](../README.md)

The four examples are JOREK regression tests with refined poloidal grids. Each runs from an equilibrium starting state with two toroidal-harmonic families, n = 0 and the perturbation harmonic, so the preconditioner has two blocks: a smaller one for n = 0 and a larger one for the perturbation. The larger block determines the solver cost.

| Example | Model | Geometry | Harmonics | Blocks, rows / nonzeros | Steps |
|---|---|---|---|---|---:|
| [pellet](../cases/pellet/README.md) | 303 | ASDEX Upgrade | n = 0, 1 | 123,858 / 30,781,310 · 247,716 / 123,125,240 | 5 |
| [aug_spi](../cases/aug_spi/README.md) | 600 | ASDEX Upgrade | n = 0, 1 | 90,810 / 28,851,390 · 181,620 / 115,405,560 | 5 |
| [rmp](../cases/rmp/README.md) | 303 | JET | n = 0, 3 | 124,299 / 31,022,047 · 248,598 / 124,088,188 | 3 |
| [tear](../cases/tear/README.md) | 303 | Circular, R/a = 10 | n = 0, 1 | 123,193 / 30,855,643 · 246,386 / 123,422,572 | 5 |

## pellet: pellet injection

Reduced MHD with parallel flow (model 303) inside the actual ASDEX Upgrade boundary on an 85 × 136 poloidal grid. A frozen fuel pellet is injected into the plasma; the figure shows the density and the n = 1 density perturbation after the first step.

## aug_spi: shattered pellet injection

Model 600 with neutrals and separate ion and electron temperatures in ASDEX Upgrade geometry on a 94 × 169 poloidal grid, with shattered pellet fragments. The figure shows the electron temperature and the neutral density near the divertor after the first step.

## rmp: resonant magnetic perturbation

Model 303 in JET geometry with toroidal periodicity 3. An n = 3 external magnetic perturbation from the JET coils is applied at the computational boundary. With `tstep = 5` this starting state diverges at step 4 with both MUMPS and PanguLU, independent of the solver, so the example runs three steps.

## tear: tearing mode

Model 303 in a large-aspect-ratio circular plasma (R/a = 10) with the q = 2 surface near mid-radius. The figure shows the toroidal current density and the safety-factor profile.

## Inputs and runs

Each `cases/<case>/input/` holds the JOREK namelist `input`, the starting state `start.h5`, and any data files the model reads. `case.json` records the compile-time configuration, the SHA-256 of every input file, the source regression test, and the reference values. See [Build and run](BUILD-AND-RUN.md) for commands and [Upstream sources](../provenance/README.md) for origins.
