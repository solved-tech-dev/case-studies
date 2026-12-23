#!/usr/bin/env python3
"""Run one DOLFINx problem under MPI and save the field in Cartesian order."""

import argparse
import json
import os
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "adapter"))

import numpy as np
from bridge import solve
from dolfinx import fem
from dolfinx.fem import petsc as fp
from mpi4py import MPI
from petsc4py import PETSc as P


def signature(A, b, keys):
    """Evaluate the same physical probe independently of PETSc numbering."""
    q, y = A.createVecRight(), A.createVecLeft()
    q.array[:] = np.sin((keys + 1) * 0.157)
    A.mult(q, y)
    values = [y.norm(), q.dot(y), q.dot(b)]
    q.destroy()
    y.destroy()
    return values


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["cube", "box", "periodic", "nonlinear"])
    parser.add_argument("backend", choices=["cpu", "gpu"])
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "work" / "results",
        help="Root for <case>/<backend>/",
    )
    args = parser.parse_args()
    comm = MPI.COMM_WORLD
    if P.ScalarType != np.float64 or P.IntType != np.int32:
        raise TypeError("PETSc must use real FP64 and 32-bit indices")
    case = ROOT / "examples" / args.case
    out = args.output / args.case / args.backend
    out.mkdir(parents=True, exist_ok=True)
    if (out / "run.json").exists() or (out / "field.npy").exists():
        raise FileExistsError(
            f"{out} already contains results. Choose another --output directory."
        )
    if args.backend == "gpu":
        plugin = ROOT / "work/build/gpu.so"
        if not plugin.is_file():
            raise FileNotFoundError("Build the plugin with scripts/build-adapter.sh")
        os.environ.update(
            FX_PLUGIN=str(plugin),
            LL_CFG=str(ROOT / "examples/common/linglongamg.json"),
            LINGLONG_INTERP_TYPE="1",
        )
    sys.path.insert(0, str(case))
    from main import problem

    cfg = json.loads((case / "case.json").read_text())
    cells = cfg["cells"]
    params = (
        args.case,
        args.backend,
        cfg["method"],
        cfg["relative_tolerance"],
        cfg["max_iterations"],
    )
    uh, extent, bc, a, L = problem(comm, cells)
    V = uh.function_space
    bs = V.dofmap.index_map_bs
    n = V.dofmap.index_map.size_local
    coords = V.tabulate_dof_coordinates()[:n, : len(cells)]
    scaled = coords * (np.array(cells) / np.array(extent))
    if not np.allclose(scaled, np.rint(scaled), rtol=0, atol=1e-5):
        raise ValueError("Expected Cartesian P1 vertices")
    shape = np.array(cells) + 1
    ids = np.ravel_multi_index(np.rint(scaled).astype(int).T, shape)
    newton = cfg.get("newton")
    target = fem.Function(V) if newton else uh
    rows = []
    for step in range(newton["max_iterations"] + 1 if newton else 1):
        b = fp.assemble_vector(L)
        base = [uh.x.petsc_vec] if newton else None
        fp.apply_lifting(b, [a], bcs=[[bc]], x0=base)
        b.ghostUpdate(addv=P.InsertMode.ADD, mode=P.ScatterMode.REVERSE)
        fp.set_bc(b, [bc], x0=base[0] if newton else None)
        if newton:
            norm = b.norm()
            if step == 0:
                initial = norm
            if norm <= max(
                newton["absolute_tolerance"], initial * newton["relative_tolerance"]
            ):
                b.destroy()
                break
            if step >= newton["max_iterations"]:
                raise RuntimeError("Newton iteration limit reached")
        A = fp.assemble_matrix(a, bcs=[bc])
        A.assemble()
        if args.case == "periodic":
            from periodic import reduce_system

            T, Ar, br = reduce_system(V, cells, A, b)
            xr = br.duplicate()
            rec = solve(Ar, br, xr, *params)
            rec["probe"] = signature(Ar, br, np.arange(*Ar.getOwnershipRange()))
            T.mult(xr, uh.x.petsc_vec)
            for obj in (xr, br, Ar, T):
                obj.destroy()
        else:
            rec = solve(A, b, target.x.petsc_vec, *params)
            rec["probe"] = signature(A, b, (bs * ids[:, None] + np.arange(bs)).ravel())
        rows.append(rec)
        if newton:
            uh.x.array[:] += target.x.array
        uh.x.scatter_forward()
        b.destroy()
        A.destroy()

    parts = comm.gather((ids, uh.x.array[: n * bs].reshape(n, bs).copy()), root=0)
    if comm.rank == 0:
        field = np.full((int(np.prod(shape)), bs), np.nan)
        for idx, values in parts:
            field[idx] = values
        if not rows or not np.isfinite(field).all():
            raise RuntimeError("Missing solution values")
        if args.case == "periodic" and not np.array_equal(
            field[: shape[1]], field[-shape[1] :]
        ):
            raise RuntimeError("Periodic traces disagree")
        data = {
            "case": args.case,
            "mode": args.backend,
            "ranks": comm.size,
            "dims": cells,
            "rows": rows,
        }
        if newton:
            data["newton_residual"] = norm
            data["newton_initial"] = initial
        np.save(out / "field.npy", field)
        (out / "run.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n"
        )
        prep = sum(row["analysis"] + row["setup"] for row in rows)
        solve_time = sum(row["solve"] for row in rows)
        print(
            f"{args.case} {args.backend} ({comm.size} ranks): {len(rows)} systems, Full = {prep + solve_time:.6f} s"
        )


if __name__ == "__main__":
    run()
