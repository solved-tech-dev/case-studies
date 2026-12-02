#ifndef ELMER_LINGLONGAMG_XIANZHIKRYLOV_H
#define ELMER_LINGLONGAMG_XIANZHIKRYLOV_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
enum { ELMER_LINGLONGAMG = 1, ELMER_XIANZHIKRYLOV = 2 };
int ElmerLinglongAMGXianzhiKrylovSolve(
    intptr_t solver_key, int backend, int device, int n, int nonzeros,
    const int *row_offsets, const int *column_indices, const double *values,
    const double *rhs, double *solution, const char *configuration,
    double relative_tolerance, double absolute_tolerance);
void ElmerLinglongAMGXianzhiKrylovFinalize(void);
#ifdef __cplusplus
}
#endif
#endif
