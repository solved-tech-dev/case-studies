// Legacy DiscreteProblem constructs this object even for assembly-only use.
// The standalone PanguLU driver handles all solves. Fail on accidental fallback.
#include "matrix.h"
#include "solvers.h"
bool CommonSolverSciPyUmfpack::_solve(Matrix *, double *) {
    throw std::logic_error("Use the external PanguLU driver");
}
bool CommonSolverSciPyUmfpack::_solve(Matrix *, cplx *) {
    throw std::logic_error("Complex systems are not supported");
}
