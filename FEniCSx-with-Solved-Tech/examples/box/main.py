"""Gaussian source in a cuboid. Based on the DOLFINx 0.12.0 PyAMG demo.

Modified for MPI assembly and the common solver interface. See LICENSE-NOTICE.md.
"""

import numpy as np
import ufl
from dolfinx import fem, mesh


def problem(comm, cells):
    extent = [3.0, 2.0, 1.0]
    domain = mesh.create_box(
        comm, [np.zeros(3), extent], cells, cell_type=mesh.CellType.tetrahedron
    )
    V = fem.functionspace(domain, ("Lagrange", 1))
    ends = mesh.locate_entities_boundary(
        domain, 2, lambda p: np.isclose(p[0], 0) | np.isclose(p[0], extent[0])
    )
    bc = fem.dirichletbc(fem.Function(V), fem.locate_dofs_topological(V, 2, ends))
    # Integrate the analytic expressions directly at the quadrature points.
    x = ufl.SpatialCoordinate(domain)
    f = 10 * ufl.exp(-((x[0] - 0.5) ** 2 + (x[1] - 0.5) ** 2) / 0.02)
    g = ufl.sin(5 * x[0])
    w, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(w), ufl.grad(v)) * ufl.dx
    L = f * v * ufl.dx + g * v * ufl.ds
    return fem.Function(V), extent, bc, fem.form(a), fem.form(L)
