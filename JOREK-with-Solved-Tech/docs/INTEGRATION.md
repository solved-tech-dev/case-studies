# JOREK and PanguLU integration

[English](INTEGRATION.md) | [简体中文](INTEGRATION.zh-CN.md) · [Home](../README.md)

## Solver entry points

```text
JOREK: assemble the implicit time-step system, build the harmonic-block preconditioner
  → mod_mumps: initialize / analyze / factorize per harmonic family
  → mod_pangulu (Fortran): collect the family's COO matrix on its first MPI rank
  → pangulu_bridge (C): COO→CSC, PanguLU analysis and factorization or refactorization
  → GMRES iterations: mod_mumps solve / solve_multiple → PanguLU solve per block
  → JOREK: update the fields, advance the time step, write output
```

JOREK's preconditioner approximates the implicit system by a block-diagonal matrix with one block per family of toroidal harmonics, each solved by its own group of MPI processes. [patches/jorek-pangulu.patch](../patches/jorek-pangulu.patch) adds `USE_PANGULU` branches at the initialize, analyze, factorize, solve, multiple-right-hand-side solve, and finalize entries of `solvers/mod_mumps.f90`. Each branch is taken only when `mmss%equilibrium` is false, so the equilibrium solve at start-up still uses MUMPS. The patch also adds the build switch, `pangulu_bridge.o`, and the PanguLU and CUDA link flags to `Makefile` and `defaults.mk`.

[mod_pangulu.f90](../adapter/mod_pangulu.f90) implements these entries for one family. [pangulu_bridge.c](../adapter/pangulu_bridge.c) and [pangulu_bridge.h](../adapter/pangulu_bridge.h) provide the C functions it calls. Matrix assembly, the GMRES iteration, time stepping, and output remain in JOREK.

## Matrix and vector data flow

1. At initialization the first rank of each family creates a PanguLU handle on GPU 0 of the process. The handle reads `PANGULU_REORDERING_METHOD` and `PANGULU_REUSE_LEVEL` from the environment (`L0` and `L2` when unset). Without `L2` reuse every factorization is a full one.
2. At factorization a family with one MPI process passes JOREK's COO arrays directly to the adapter, without copies. A family with several processes gathers the local COO pieces on its first rank with `MPI_Gatherv`; when the indices are unchanged from the previous step, only the values are gathered.
3. The adapter builds CSC storage in parallel with OpenMP, sums duplicate entries in COO order, and records the COO index of every CSC entry. It uploads the matrix and runs `ANALYSIS` and `NUMERIC_FACTORISATION`.
4. On later factorizations the adapter compares the COO indices byte by byte with the cached ones. If they are unchanged, it uploads only the COO values, gathers them into CSC order on the GPU with cuSPARSE, and runs `REFACTORISATION`. If the structure changed, or the refactorization fails, it rebuilds the handle and performs a full factorization.
5. During GMRES each preconditioner application calls `SOLVE` on the first rank of each family with one or more right-hand sides, keeping JOREK's centralized right-hand-side layout.

PanguLU factorizes without dynamic pivoting. For pellet, aug_spi, and rmp, the relative residual of a single block solve is 1e-2 to 0.2; the outer GMRES iteration absorbs it, and the iteration counts stay within one of the MUMPS runs. See [Checking a calculation](VALIDATION.md).

## Object lifecycle and reuse

The PanguLU handle, CSC structure, COO-to-CSC mapping, and GPU buffers persist across time steps for each family. JOREK decides when to rebuild the preconditioner; each rebuild calls factorization once per family, and the adapter chooses between full factorization and refactorization as above. The handle and buffers are released at finalize.

In the four examples both families perform a full factorization at the first step. pellet refactorizes both families at step 4, rmp at every later step, and aug_spi and tear reuse the first factorization for all five steps.

## Timing output

| Record | Content |
|---|---|
| `PANGULU bridge: config` | Reordering and reuse levels in effect |
| `PANGULU bridge: COO to CSC` | Block size, structure check, and conversion time of a full call |
| `PANGULU bridge: full factor` | Upload, handle setup, analysis, and numerical factorization times |
| `PANGULU bridge: refactor` | Structure check, value upload, GPU gather, and refactorization times |
| `PANGULU bridge: call total` | Wall time of one adapter call and its mode |
| JOREK `Elapsed time factorize` | Factorization time as measured by JOREK, including MPI collection |

The `PANGULU fortran` record of the first rank gives the time spent gathering the matrix of a multi-process family.

## Interface scope

The adapter supports real double-precision systems, one PanguLU handle per harmonic family on one GPU, and 32-bit or 64-bit COO indices. The examples use two MPI processes, one per family, sharing a single GPU. Complex preconditioners, other JOREK solver back ends, and multi-GPU families are outside the tested interface.

Compilation and run commands are in [Build and run](BUILD-AND-RUN.md).
