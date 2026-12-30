"""PETSc PC for the two planar models and a CSR driver shared with torsion."""
from contextvars import ContextVar
from pathlib import Path
import subprocess
import os

import firedrake as fd
import numpy as np
from scipy.sparse import csr_matrix

_active = ContextVar("firedrake_pangulu_run")


def solve_csr(matrix, rhs, out, replay=None):
    """Write one FP64 CSR system and verify the returned coefficient vector."""
    a = matrix.tocsr()
    n = a.shape[0]
    if a.shape != (n, n) or n >= 2**31 or a.nnz >= 2**31:
        raise ValueError("Expected a square matrix with 32-bit column indices")
    if a.dtype != np.float64 or rhs.dtype != np.float64 or rhs.shape != (n,):
        raise ValueError("Only real FP64 with a single RHS is supported")
    a.sort_indices()
    if not a.has_canonical_format or not np.isfinite(a.data).all():
        raise ValueError("Invalid CSR values or duplicate coordinates")
    norm = np.linalg.norm(rhs)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("A finite nonzero RHS is required")
    system = out / "system.bin"
    with system.open("wb") as stream:
        for values, dtype in [([n, a.nnz, 8], "<i8"), (a.indptr, "<i8"),
                              (a.indices, "<i4"), (a.data, "<f8"), (rhs, "<f8")]:
            np.asarray(values, dtype=dtype).tofile(stream)
    print(f"CSR n={n} stored={a.nnz} nnz={np.count_nonzero(a.data)}", flush=True)
    if replay is None:
        exe = Path(__file__).resolve().parents[1] / "build" / "pangulu_solve"
        result = out / "solution.bin"
        env = dict(os.environ, OMP_NUM_THREADS=os.getenv("PANGULU_THREADS", "40"))
        subprocess.run([exe, system, result], check=True, env=env)
    else:
        result = Path(replay)
    if result.stat().st_size != 8*n:
        raise ValueError("Unexpected solution file size")
    x = np.fromfile(result, dtype="<f8")
    residual = np.linalg.norm(a @ x - rhs) / norm
    if not (residual <= 1.e-8):
        raise RuntimeError(f"Relative residual too large: {residual:.4e}")
    print(f"CHECK relative_residual={residual:.12e}", flush=True)
    return x


class PanguLUPC:
    """One direct application, called through a PETSc PREONLY KSP."""
    def setUp(self, pc):
        self.matrix = pc.getOperators()[0]
        if self.matrix.getComm().getSize() != 1:
            raise ValueError("MPI size must be one")

    def apply(self, pc, x, y):
        row, col, val = self.matrix.getValuesCSR()
        a = csr_matrix((val, col, row), shape=self.matrix.getSize())
        out, replay = _active.get()
        y.getArray()[:] = solve_csr(a, x.getArray(readonly=True).copy(), out, replay)


def solve_variational(space, a, load, bc, out, replay):
    # Firedrake converts the PETSc correction into the signed physical displacement.
    u = fd.Function(space, name="Displacement")
    token = _active.set((out, replay))
    try:
        fd.solve(a == load, u, bcs=bc, solver_parameters={
            "mat_type": "aij", "ksp_type": "preonly", "pc_type": "python",
            "pc_python_type": "adapter.pangulu.PanguLUPC",
        })
    finally:
        _active.reset(token)
    coordinates = fd.Function(space).interpolate(fd.SpatialCoordinate(space.mesh()))
    np.savez(out / "field.npz", coordinates=coordinates.dat.data_ro,
             displacement=u.dat.data_ro)
