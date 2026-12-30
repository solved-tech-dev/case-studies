"""P2 cantilever with a uniform downward end traction."""
import firedrake as fd
from adapter.pangulu import solve_variational


def run(out, replay=None):
    mesh = fd.RectangleMesh(720, 180, 4., 1.)
    V = fd.VectorFunctionSpace(mesh, "CG", 2)
    u, v = fd.TrialFunction(V), fd.TestFunction(V)
    E, nu = 200., .3
    mu = E / (2*(1+nu))
    lam = E*nu / ((1+nu)*(1-2*nu))
    a = (2*mu*fd.inner(fd.sym(fd.grad(u)), fd.sym(fd.grad(v)))
         + lam*fd.div(u)*fd.div(v)) * fd.dx
    load = fd.inner(fd.Constant((0., -1.)), v) * fd.ds(2)
    bc = fd.DirichletBC(V, 0, 1)
    solve_variational(V, a, load, bc, out, replay)
