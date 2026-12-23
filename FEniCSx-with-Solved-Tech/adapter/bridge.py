"""In-application PETSc MPI and XianzhiKrylov device paths. All arrays FP64."""

import ctypes as C
import json
import os
import time
from pathlib import Path

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc as P

comm = MPI.COMM_WORLD
CONFIG = Path(__file__).resolve().parents[1] / "examples" / "common"


class Row(C.Structure):
    _fields_ = [(s, C.c_double) for s in ("analysis", "setup", "solve")] + [
        (s, C.c_int) for s in ("it", "route", "fallback", "converged", "calls")
    ]


def krylov_config(method, tol, limit):
    config = json.loads((CONFIG / "xianzhikrylov.json").read_text())
    solver = config["solver"]
    solver.update(method=method, relative_tolerance=tol, max_iterations=limit)
    return json.dumps(config).encode()


def device(A, b, x, method, tol, limit):
    """Collect owned rows in PETSc global order, solve once, scatter owned x."""
    group = A.getComm().tompi4py()
    group.Barrier()
    start = time.perf_counter()
    n, m = A.getSize()
    valid = (
        A.getType() in ("seqaij", "mpiaij")
        and A.isAssembled()
        and n == m
        and P.IntType == np.int32
        and P.ScalarType == np.float64
        and b.getSize() == x.getSize() == n
        and b.getOwnershipRange() == x.getOwnershipRange() == A.getOwnershipRange()
        and all(
            group.Compare(v.getComm().tompi4py()) in (MPI.IDENT, MPI.CONGRUENT)
            for v in (b, x)
        )
    )
    if not group.allreduce(valid, op=MPI.LAND):
        raise ValueError(
            "Expected assembled square FP64/I32 AIJ with matching vector ownership"
        )

    # MPIAIJ returns local offsets but global column indices, including remote columns.
    offsets, cols, vals = A.getValuesCSR()
    rows, entries = zip(*group.allgather((len(offsets) - 1, len(vals))))
    nz = sum(entries)
    if sum(rows) != n or max(nz + 2 * n, n + 1 + nz) > np.iinfo(np.int32).max:
        raise OverflowError("Invalid size for GPU plugin I32 buffers")

    root = group.rank == 0
    buffers = None
    error = None
    if root:
        try:
            buffers = (
                np.empty(n + 1, np.int32),
                np.empty(nz, np.int32),
                np.empty(nz),
                np.empty(n),
                np.zeros(n),
            )
        except Exception as exc:
            error = repr(exc)
    error = group.bcast(error)
    if error:
        raise RuntimeError(error)
    ia, ja, a, rhs, sol = buffers if root else (None,) * 5

    def gather(local, target, sizes):
        group.Gatherv(local, [target, (sizes, None)] if root else None)

    gather(np.diff(offsets), ia[1:] if root else None, rows)
    gather(cols, ja, entries)
    gather(vals, a, entries)
    gather(b.array_r, rhs, rows)
    rec = None
    if root:
        try:
            ia[0] = 0
            np.cumsum(ia[1:], dtype=np.int32, out=ia[1:])
            if ia[-1] != nz:
                raise ValueError("Inconsistent CSR row lengths")
            ready = time.perf_counter()
            rec = _solve_csr(ia, ja, a, rhs, sol, method, tol, limit)
            rec.update(gather=ready - start, plugin=time.perf_counter() - ready)
        except Exception as exc:
            error = repr(exc)
    # All ranks must take the same branch before Scatterv, including on SDK errors.
    error, rec = group.bcast((error, rec))
    if error:
        raise RuntimeError(error)
    group.Scatterv([sol, (rows, None)] if root else None, x.array)
    group.Barrier()
    rec["wall"] = group.bcast(time.perf_counter() - start)
    return rec


def _solve_csr(ia, ja, a, b, x, method, tol, limit):
    raw = krylov_config(method, tol, limit)
    api = C.CDLL(os.environ["FX_PLUGIN"]).gpu_solve
    api.argtypes = [C.c_int, C.c_int] + [C.c_void_p] * 5 + [C.POINTER(Row), C.c_char_p]
    api.restype = C.c_int
    r = Row()
    vectors = [ia, ja, a, b, x]
    if not all(v.flags.c_contiguous for v in vectors):
        raise ValueError("CUDA plugin requires contiguous CSR and vector buffers")
    status = api(len(x), len(a), *(v.ctypes.data for v in vectors), C.byref(r), raw)
    rec = {s: getattr(r, s) for s, _ in r._fields_}
    if status not in (0, 1) or not r.converged or r.fallback or r.it != r.calls:
        raise RuntimeError(f"GPU solve failed (status={status}, details={rec})")
    return rec


def host(A, b, x, name, method, tol, limit):
    comm = A.getComm().tompi4py()
    k = P.KSP().create(comm)
    k.setOperators(A)
    k.setType(method)
    k.setGMRESRestart(30)
    k.setPCSide(P.PC.Side.RIGHT)
    k.setNormType(P.KSP.NormType.UNPRECONDITIONED)
    k.setTolerances(rtol=tol, max_it=limit)
    pc = k.getPC()
    pc.setType("hypre")
    pc.setHYPREType("boomeramg")
    opts = P.Options()
    config = json.loads((CONFIG / "boomeramg.json").read_text())
    for key, val in config.items():
        opts["pc_hypre_boomeramg_" + key] = val
    k.setFromOptions()
    if k.getType() != method or pc.getHYPREType() != "boomeramg":
        raise RuntimeError("Expected PETSc FGMRES with BoomerAMG")
    comm.Barrier()
    start = time.perf_counter()
    k.setUp()
    mid = time.perf_counter()
    k.solve(b, x)
    end = time.perf_counter()
    durations = comm.allgather((mid - start, end - mid))
    setup, solve = max(durations, key=sum)
    it = k.getIterationNumber()
    reason = k.getConvergedReason()
    k.destroy()
    if reason <= 0:
        raise RuntimeError(f"CPU failure {reason}")
    return {
        "analysis": 0,
        "setup": setup,
        "solve": solve,
        "it": it,
        "converged": 1,
        "reason": int(reason),
    }


def solve(A, b, x, name, mode, method, tol, limit):
    if mode not in ("cpu", "gpu") or method != "fgmres":
        raise ValueError("Select cpu or gpu with fgmres")
    x.set(0.0)
    if mode == "gpu":
        rec = device(A, b, x, method, tol, limit)
    else:
        rec = host(A, b, x, name, method, tol, limit)
    r = b.duplicate()
    A.mult(x, r)
    r.axpy(-1, b)
    norm = b.norm()
    rel = r.norm() / (norm or 1.0)
    r.destroy()
    rec.update(
        n=A.getSize()[0],
        nnz=int(A.getInfo()["nz_used"]),
        rhs=norm,
        rel=rel,
        xnorm=x.norm(),
        anorm=A.norm(),
        tol=tol,
        limit=limit,
        method=method,
    )
    if comm.rank == 0:
        print(json.dumps(rec), flush=True)
    if not np.isfinite(rel) or rel > tol:
        raise RuntimeError(f"{name}: true residual {rel:g} exceeds {tol:g}")
    return rec
