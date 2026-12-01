# Upstream sources

[English](README.md) | [简体中文](README.zh-CN.md) · [Home](../README.md)

The build uses JOREK from [github.com/iterorganization/JOREK](https://github.com/iterorganization/JOREK) at revision [eaf299a66774dc6af66a86c9fad6b369cc43a459](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459) (2026-10-27). The source is not vendored: [Build and run](../docs/BUILD-AND-RUN.md) clones this revision and applies [patches/jorek-pangulu.patch](../patches/jorek-pangulu.patch), which changes `Makefile`, `defaults.mk`, and `solvers/mod_mumps.f90`. Source files keep their copyright, author, and license notices.

| Example | JOREK regression test |
|---|---|
| `pellet` | [pellet_303_aug](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/pellet_303_aug) |
| `aug_spi` | [AUGSPI_600_vpar_TiTe_rhon](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon) |
| `rmp` | [rmp_single_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/rmp_single_303) |
| `tear` | [tear_circ_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/tear_circ_303) |

Each example keeps the physics settings and compile-time configuration of its regression test. The poloidal grids were refined, and `cases/<case>/input/start.h5` is the equilibrium computed on the refined grid by the same JOREK revision. The rmp example runs three time steps instead of five; see [Examples](../docs/CASES.md).

PanguLU, CUDA, MUMPS, and the other dependencies are external. Their SDKs and licenses are installed separately.
