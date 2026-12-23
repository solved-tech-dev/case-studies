"""P1 Poisson problem with mixed boundary conditions on a unit cube.

Based on FEniCS performance-test, Copyright (C) 2017-2022
Chris N. Richardson and Garth N. Wells. See LICENSE-NOTICE.md.
"""

import numpy as np
import ufl
from dolfinx import fem, mesh


def problem(comm, cells):
    extent = [1.0] * 3
    domain = mesh.create_box(
        comm, [np.zeros(3), extent], cells, cell_type=mesh.CellType.tetrahedron
    )
    V = fem.functionspace(domain, ("Lagrange", 1))
    ends = mesh.locate_entities_boundary(
        domain, 2, lambda p: np.isclose(p[0], 0) | np.isclose(p[0], 1)
    )
    bc = fem.dirichletbc(fem.Function(V), fem.locate_dofs_topological(V, 2, ends))
    # Interpolate both loads in the same P1 space as the unknown.
    f, g = fem.Function(V), fem.Function(V)
    f.interpolate(
        lambda p: 10 * np.exp(-((p[0] - 0.5) ** 2 + (p[1] - 0.5) ** 2) / 0.02)
    )
    g.interpolate(lambda p: np.sin(5 * p[0]))
    w, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(w), ufl.grad(v)) * ufl.dx
    L = f * v * ufl.dx + g * v * ufl.ds
    return fem.Function(V), extent, bc, fem.form(a), fem.form(L)
