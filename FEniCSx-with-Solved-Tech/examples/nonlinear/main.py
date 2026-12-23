"""Nonlinear Poisson problem with a manufactured solution.

Adapted from Jørgen S. Dokken's DOLFINx tutorial (CC BY 4.0).
The driver assembles a new Jacobian at each Newton step. See LICENSE-NOTICE.md.
"""

import numpy as np
import ufl
from dolfinx import fem, mesh


def problem(comm, cells):
    extent = [1.0, 1.0]
    domain = mesh.create_rectangle(
        comm, [np.zeros(2), extent], cells, cell_type=mesh.CellType.triangle
    )
    V = fem.functionspace(domain, ("Lagrange", 1))
    sides = mesh.locate_entities_boundary(
        domain, 1, lambda p: np.full(p.shape[1], True)
    )
    g = fem.Function(V)
    g.interpolate(lambda p: 1 + p[0] + 2 * p[1])
    bc = fem.dirichletbc(g, fem.locate_dofs_topological(V, 1, sides))
    x = ufl.SpatialCoordinate(domain)
    exact = 1 + x[0] + 2 * x[1]
    f = -ufl.div((1 + exact**2) * ufl.grad(exact))
    uh = fem.Function(V)
    w, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    F = (1 + uh**2) * ufl.dot(ufl.grad(uh), ufl.grad(v)) * ufl.dx - f * v * ufl.dx
    return uh, extent, bc, fem.form(ufl.derivative(F, uh, w)), fem.form(-F)
