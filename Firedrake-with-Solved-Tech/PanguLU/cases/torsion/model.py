"""Assemble identical tetrahedral segments of a prismatic bar along x."""
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
import firedrake as fd
from adapter.pangulu import solve_csr

STEP = np.array([16./640, 1./22, 1./22])


def segment(size, clamp=False):
    mesh = fd.BoxMesh(*map(int, size), *map(float, size * STEP))
    V = fd.VectorFunctionSpace(mesh, "CG", 1)
    u, v = fd.TrialFunction(V), fd.TestFunction(V)
    x, y, z = fd.SpatialCoordinate(mesh)
    E, nu = 200., .3
    mu = E / (2*(1+nu))
    lam = E*nu / ((1+nu)*(1-2*nu))
    a = (2*mu*fd.inner(fd.sym(fd.grad(u)), fd.sym(fd.grad(v)))
         + lam*fd.div(u)*fd.div(v)) * fd.dx
    load = fd.inner(fd.as_vector((0., .5-z, y-.5)), v) * fd.ds(2)
    bcs = [fd.DirichletBC(V, 0, 1)] if clamp else []
    matrix = fd.assemble(a, bcs=bcs, mat_type="aij")
    b = fd.assemble(load)
    for bc in bcs:
        bc.zero(b)
    ptr, col, val = matrix.petscmat.getValuesCSR()
    xyz = np.rint(mesh.coordinates.dat.data_ro / STEP).astype(np.int32)
    n = 3 * len(xyz)
    if len(ptr) != n + 1:
        raise ValueError("Expected three displacements per vertex")
    return xyz, csr_matrix((val, col, ptr), shape=(n, n)), b.dat.data_ro.ravel().copy()


def indices(xyz, size):
    nodes = (xyz[:, 0]*(size[1]+1) + xyz[:, 1])*(size[2]+1) + xyz[:, 2]
    return (3*nodes[:, None] + np.arange(3, dtype=np.int32)).ravel()


def assemble(size, count):
    total = size * np.array([count, 1, 1], dtype=np.int32)
    xyz, K, F = segment(size)
    K = K.tocoo()
    n = int(3 * np.prod(total + 1))
    rows = np.empty((count, K.nnz), dtype=np.int32)
    cols = np.empty_like(rows)
    rhs = np.zeros(n)
    for i in range(count):
        # Adjacent segments share a plane of nodes. Sum entries on that plane.
        offset = np.array([i*size[0], 0, 0], dtype=np.int32)
        idx = indices(xyz + offset, total)
        rows[i], cols[i] = idx[K.row], idx[K.col]
        if i == count - 1:
            rhs[idx] += F
    A = coo_matrix((np.tile(K.data, count), (rows.ravel(), cols.ravel())),
                   shape=(n, n)).tocsr()
    A.sort_indices()
    fixed = np.arange(n) < 3*(total[1]+1)*(total[2]+1)
    diag = A.diagonal()
    A.data[fixed[A.indices]] = 0
    A.data[np.repeat(fixed, np.diff(A.indptr))] = 0
    diag[fixed] = 1.
    A.setdiag(diag)
    A.sort_indices()
    rhs[fixed] = 0.
    return A, rhs


def check_assembly():
    small = np.array([3, 3, 3], dtype=np.int32)
    total = small * np.array([2, 1, 1], dtype=np.int32)
    B, b = assemble(small, 2)
    xyz, K, F = segment(total, clamp=True)
    order = indices(xyz, total).argsort()
    error_A = abs(B - K[order, :][:, order]).max()
    error_b = abs(b - F[order]).max()
    if K.nnz != B.nnz or not (error_A < 1e-11 and error_b < 1e-12):
        raise RuntimeError("Subdomain test failed")
    print(f"Subdomain check: matrix {error_A:.3e}, load {error_b:.3e}", flush=True)


def run(out, replay=None):
    check_assembly()
    A, rhs = assemble(np.array([16, 22, 22], dtype=np.int32), 40)
    x = solve_csr(A, rhs, out, replay)
    xyz = np.indices((641, 23, 23)).reshape(3, -1).T * STEP
    np.savez(out / "field.npz", coordinates=xyz, displacement=x.reshape(-1, 3))
