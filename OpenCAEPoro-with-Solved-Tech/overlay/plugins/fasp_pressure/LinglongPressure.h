#ifndef OCP_FASP_LINGLONG_PRESSURE_H
#define OCP_FASP_LINGLONG_PRESSURE_H
#ifdef __cplusplus
extern "C" {
#endif
int ocp_fasp_linglong_enabled(void);
void ocp_fasp_linglong_setup(int n, int nnz, const int *ia, const int *ja, const double *a);
void ocp_fasp_linglong_cycle(const double *b, double *x);
void ocp_fasp_linglong_release(void);
#ifdef __cplusplus
}
#endif
#endif
