// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Standalone PanguLU driver for a matrix exported from JOREK.
 *
 * The matrix is converted to CSC on the host (int64 column pointers, int32
 * row indices, as in the JOREK adapter; not timed) and uploaded to the GPU
 * (timed separately, not counted). Each repetition: new handle ->
 * configuration (reordering L0/L1, reuse L2) -> ANALYSIS -> NUMERIC -> SOLVE ->
 * REFACTORISATION with the same values -> SOLVE -> destroy, with
 * cudaDeviceSynchronize after each phase.
 * With irsteps > 0 each solve is followed by irsteps steps of iterative
 * refinement (host residual, solve for the correction, update), counted in
 * the solve time.
 *
 * Usage: pangulu_drv matrix.csr reorder(0=L0,1=L1) reps [irsteps] [algo(-1=default)] [ngpu(0=default)] */
#include "gpu_common.h"
#include "pangulu.h"

#define PK(x) do { pangulu_status_t s_ = (x); if (s_ != PANGULU_STATUS_SUCCESS) { fprintf(stderr, "PanguLU %s failed status %d\n", #x, (int)s_); return 7; } } while (0)

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: pangulu_drv m.csr reorder reps\n"); return 1; }
    int reorder = atoi(argv[2]), reps = atoi(argv[3]), irs = argc > 4 ? atoi(argv[4]) : 0;
    int algo = argc > 5 ? atoi(argv[5]) : -1, ngpu = argc > 6 ? atoi(argv[6]) : 0;
    csr_t m; read_csr(argv[1], &m);
    int64_t n = m.n, nnz = m.nnz;
    /* CSR -> CSC on the host, not timed */
    int64_t *cp = calloc(n + 1, 8); int32_t *ri = malloc(nnz * 4); double *cv = malloc(nnz * 8);
    for (int64_t k = 0; k < nnz; ++k) cp[m.ci[k] + 1]++;
    for (int64_t j = 0; j < n; ++j) cp[j + 1] += cp[j];
    int64_t *pos = malloc(n * 8); memcpy(pos, cp, n * 8);
    for (int64_t i = 0; i < n; ++i)
        for (int64_t k = m.rp[i]; k < m.rp[i + 1]; ++k) { int64_t q = pos[m.ci[k]]++; ri[q] = (int32_t)i; cv[q] = m.av[k]; }
    free(pos);
    char err[512] = {0}; int lic = -99;
#ifndef NO_LICENSE_STATUS
    lic = pangulu_license_status(err, sizeof err);
#endif
    printf("matrix %s n=%lld nnz=%lld version=%s reorder=L%d reps=%d irsteps=%d algo=%d ngpu=%d license_status=%d %s\n", argv[1], (long long)n, (long long)nnz, PANGULU_VERSION_STRING, reorder, reps, irs, algo, ngpu, lic, err);
    CK(cudaSetDevice(0));
    CK(cudaFree(0));
    { size_t fr, tot; cudaMemGetInfo(&fr, &tot); g_base_used = tot - fr; printf("gpu base used %.2f GiB of %.2f GiB\n", g_base_used / 1073741824.0, tot / 1073741824.0); }
    double tu = wall();
    int64_t *d_cp; int32_t *d_ri; double *d_cv, *d_b, *d_x;
    CK(cudaMalloc((void **)&d_cp, (n + 1) * 8)); CK(cudaMalloc((void **)&d_ri, nnz * 4)); CK(cudaMalloc((void **)&d_cv, nnz * 8));
    CK(cudaMalloc((void **)&d_b, n * 8)); CK(cudaMalloc((void **)&d_x, n * 8));
    CK(cudaMemcpy(d_cp, cp, (n + 1) * 8, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_ri, ri, nnz * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_cv, cv, nnz * 8, cudaMemcpyHostToDevice));
    CK(cudaDeviceSynchronize());
    printf("upload %.3f s (CSC %.2f GiB, not in solver time)\n", wall() - tu, ((n + 1) * 8.0 + nnz * 12.0) / 1073741824.0);
    double *x = malloc(n * 8), *rr = malloc(n * 8), *dx = malloc(n * 8);
    double best[5] = { 1e30, 1e30, 1e30, 1e30, 1e30 }, bfirst = 1e30, bref = 1e30;
    for (int r = 0; r < reps; ++r) {
        pangulu_handle_t h = NULL; pangulu_matrix_t A = NULL; pangulu_vector_t X = NULL, B = NULL;
        double tc = wall();
        PK(pangulu_create(0, &h));
        PK(pangulu_config_set(h, PANGULU_REORDERING_METHOD, reorder ? L1 : L0));
        PK(pangulu_config_set(h, PANGULU_REUSE_LEVEL, L2));
#ifdef P48
        if (algo >= 0) PK(pangulu_reordering_algo_set(h, (pangulu_reordering_algo_t)algo));
        if (ngpu > 0) PK(pangulu_config_set(h, PANGULU_GPU_COUNT, (pangulu_config_value_t)ngpu));
#endif
        PK(pangulu_matrix_create(&A, PANGULU_MATRIX_LAYOUT_CSC, n, n, nnz, 1, d_cp, d_ri, d_cv,
                                 PANGULU_R_64I, PANGULU_R_32I, PANGULU_R_64F, PANGULU_LU, PANGULU_MEMORY_DEVICE));
        PK(pangulu_vector_create(&B, n, d_b, PANGULU_R_64F, PANGULU_MEMORY_DEVICE));
        PK(pangulu_vector_create(&X, n, d_x, PANGULU_R_64F, PANGULU_MEMORY_DEVICE));
        CK(cudaDeviceSynchronize());
        double tcreate = wall() - tc;
        const pangulu_phase_t ph[5] = { PANGULU_PHASE_ANALYSIS, PANGULU_PHASE_NUMERIC_FACTORISATION, PANGULU_PHASE_SOLVE,
                                        PANGULU_PHASE_REFACTORISATION, PANGULU_PHASE_SOLVE };
        double t[5];
        for (int p = 0; p < 5; ++p) {
            int solve = (p == 2 || p == 4);
            if (solve) { CK(cudaMemcpy(d_b, m.b, n * 8, cudaMemcpyHostToDevice)); CK(cudaMemset(d_x, 0, n * 8)); CK(cudaDeviceSynchronize()); }
            double t0 = wall();
            pangulu_status_t s = pangulu_execute(h, ph[p], A, solve ? X : NULL, solve ? B : NULL);
            CK(cudaDeviceSynchronize());
            if (solve && irs > 0 && s == PANGULU_STATUS_SUCCESS) {
                CK(cudaMemcpy(x, d_x, n * 8, cudaMemcpyDeviceToHost));
                for (int it = 0; it < irs; ++it) {
#pragma omp parallel for
                    for (int64_t i = 0; i < n; ++i) { double ax = 0; for (int64_t k = m.rp[i]; k < m.rp[i + 1]; ++k) ax += m.av[k] * x[m.ci[k]]; rr[i] = m.b[i] - ax; }
                    CK(cudaMemcpy(d_b, rr, n * 8, cudaMemcpyHostToDevice));
                    s = pangulu_execute(h, PANGULU_PHASE_SOLVE, A, X, B);
                    CK(cudaDeviceSynchronize());
                    CK(cudaMemcpy(dx, d_x, n * 8, cudaMemcpyDeviceToHost));
                    for (int64_t i = 0; i < n; ++i) x[i] += dx[i];
                }
                CK(cudaMemcpy(d_x, x, n * 8, cudaMemcpyHostToDevice));
            }
            t[p] = wall() - t0;
            mem_mark();
            if (s != PANGULU_STATUS_SUCCESS) {
#ifdef P48
                uint64_t ec = 0; pangulu_get_last_internal_error_code(h, &ec); fprintf(stderr, "internal error 0x%016llx\n", (unsigned long long)ec);
#endif
                fprintf(stderr, "PanguLU phase %d failed status %d (rep %d)\n", p, (int)s, r); return 8; }
            if (solve) { CK(cudaMemcpy(x, d_x, n * 8, cudaMemcpyDeviceToHost)); printf("  rep %d phase %d relres %.3e\n", r, p, relres(&m, x)); }
        }
        printf("REP %d analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f | handle %.3f | peak used %.2f GiB\n",
               r, t[0], t[1], t[2], t[3], t[4], t[0] + t[1] + t[2], t[3] + t[4], tcreate, g_peak_used / 1073741824.0);
        fflush(stdout);
        for (int p = 0; p < 5; ++p) if (t[p] < best[p]) best[p] = t[p];
        if (t[0] + t[1] + t[2] < bfirst) bfirst = t[0] + t[1] + t[2];
        if (t[3] + t[4] < bref) bref = t[3] + t[4];
        pangulu_vector_destroy(X); pangulu_vector_destroy(B); pangulu_matrix_destroy(A); pangulu_destroy(h);
    }
    printf("BEST analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f | peak used (after phases) %.2f GiB\n",
           best[0], best[1], best[2], best[3], best[4], bfirst, bref, g_peak_used / 1073741824.0);
    return 0;
}
