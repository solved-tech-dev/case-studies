"""Two-component diffusion on a square, periodic in x.

Based on demo_periodic_geometrical.py, Copyright (C) Jørgen S. Dokken
2020-2022. See LICENSE-NOTICE.md.
"""

import numpy as np
import ufl
from dolfinx import fem, mesh


def problem(comm, cells):
    extent = [1.0, 1.0]
    domain = mesh.create_rectangle(
        comm, [np.zeros(2), extent], cells, cell_type=mesh.CellType.triangle
    )
    V = fem.functionspace(domain, ("Lagrange", 1, (2,)))
    ends = mesh.locate_entities_boundary(
        domain, 1, lambda p: np.isclose(p[1], 0) | np.isclose(p[1], 1)
    )
    bc = fem.dirichletbc(fem.Function(V), fem.locate_dofs_topological(V, 1, ends))
    x = ufl.SpatialCoordinate(domain)
    f = ufl.as_vector(
        (
            x[0] * ufl.sin(5 * np.pi * x[1])
            + ufl.exp(-((x[0] - 0.9) ** 2 + (x[1] - 0.5) ** 2) / 0.02),
            0.3 * x[1],
        )
    )
    w, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(w), ufl.grad(v)) * ufl.dx
    L = ufl.inner(f, v) * ufl.dx
    return fem.Function(V), extent, bc, fem.form(a), fem.form(L)
