"""Exact elimination for matching P1 periodic faces on a tensor grid."""

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc


def reduce_system(V, dims, A, b):
    # Define the global reduced numbering by grid position, not by MPI rank.
    # On the right face reset i to zero, identifying both vector components.
    nx, ny = dims
    n = V.dofmap.index_map.size_local
    xy = np.rint(V.tabulate_dof_coordinates()[:n, :2] * dims).astype(np.int32)
    ids = (xy[:, 0] % nx) * (ny + 1) + xy[:, 1]
    cols = (ids[:, None] * 2 + np.arange(2, dtype=np.int32)).reshape(-1)
    assert A.getLocalSize()[0] == len(cols)
    p = PETSc.Mat().createAIJ(
        ((2 * n, A.getSize()[0]), (PETSc.DECIDE, 2 * nx * (ny + 1))),
        nnz=(1, 1),
        comm=MPI.COMM_WORLD,
    )
    p.setValuesCSR(np.arange(2 * n + 1, dtype=np.int32), cols, np.ones(2 * n))
    p.assemble()
    reduced = A.ptap(p)
    rhs = p.createVecRight()
    p.multTranspose(b, rhs)
    return p, reduced, rhs
