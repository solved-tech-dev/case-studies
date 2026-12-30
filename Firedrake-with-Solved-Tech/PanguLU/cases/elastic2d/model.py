"""P1 plane strain on a square, fixed on all four edges."""
import firedrake as fd
from adapter.pangulu import solve_variational


def run(out, replay=None):
    mesh = fd.UnitSquareMesh(720, 720)
    V = fd.VectorFunctionSpace(mesh, "CG", 1)
    u, v = fd.TrialFunction(V), fd.TestFunction(V)
    mu, lam = fd.Constant(1.0), fd.Constant(1.0)
    e = fd.sym(fd.grad(u))
    stress = 2 * mu * e + lam * fd.tr(e) * fd.Identity(2)
    a = fd.inner(stress, fd.sym(fd.grad(v))) * fd.dx
    load = fd.inner(fd.Constant((0., -1.)), v) * fd.dx
    bc = fd.DirichletBC(V, fd.Constant((0., 0.)), "on_boundary")
    solve_variational(V, a, load, bc, out, replay)
