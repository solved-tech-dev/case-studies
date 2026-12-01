// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Standalone NVIDIA cuDSS driver for a matrix exported from JOREK.
 *
 * cuDSS runs with its default configuration: CUDSS_MTYPE_GENERAL, full view,
 * zero-based CSR. Optional arguments change the reordering, host threading,
 * matching or refinement; the reference runs pass none of them.
 * The CSR upload to the GPU is timed separately and not counted.
 *
 * Each repetition: new handle/config/data -> ANALYSIS -> FACTORIZATION ->
 * SOLVE -> REFACTORIZATION with the same values -> SOLVE, with
 * cudaDeviceSynchronize after each phase.
 *
 * Usage: cudss_drv matrix.csr reorder_alg(0=default) host_threads(0=default) reps
 *                  [mtlayer.so|-] [matching_alg(-1=default)] [ir_n_steps(-1=default)] */
#include "gpu_common.h"
#include "cudss.h"

#define DK(x) do { cudssStatus_t s_ = (x); if (s_ != CUDSS_STATUS_SUCCESS) { fprintf(stderr, "cuDSS %s failed status %d\n", #x, (int)s_); return 7; } } while (0)

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: cudss_drv m.csr reorder host_threads reps [mtlayer.so]\n"); return 1; }
    int ralg = atoi(argv[2]), nth = atoi(argv[3]), reps = atoi(argv[4]);
    const char *mtlib = (argc > 5 && strcmp(argv[5], "-")) ? argv[5] : NULL;
    int malg = argc > 6 ? atoi(argv[6]) : -1, irn = argc > 7 ? atoi(argv[7]) : -1;
    csr_t m; read_csr(argv[1], &m);
    int64_t n = m.n, nnz = m.nnz;
    int maj, min, pat; cudssGetProperty(MAJOR_VERSION, &maj); cudssGetProperty(MINOR_VERSION, &min); cudssGetProperty(PATCH_LEVEL, &pat);
    printf("matrix %s n=%lld nnz=%lld cudss=%d.%d.%d reorder_alg=%d host_threads=%d reps=%d matching_alg=%d ir_n_steps=%d\n", argv[1], (long long)n, (long long)nnz, maj, min, pat, ralg, nth, reps, malg, irn);
    CK(cudaSetDevice(0)); CK(cudaFree(0));
    { size_t fr, tot; cudaMemGetInfo(&fr, &tot); g_base_used = tot - fr; printf("gpu base used %.2f GiB of %.2f GiB\n", g_base_used / 1073741824.0, tot / 1073741824.0); }
    double tu = wall();
    int32_t *d_rp, *d_ci; double *d_av, *d_b, *d_x;
    CK(cudaMalloc((void **)&d_rp, (n + 1) * 4)); CK(cudaMalloc((void **)&d_ci, nnz * 4)); CK(cudaMalloc((void **)&d_av, nnz * 8));
    CK(cudaMalloc((void **)&d_b, n * 8)); CK(cudaMalloc((void **)&d_x, n * 8));
    CK(cudaMemcpy(d_rp, m.rp, (n + 1) * 4, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_ci, m.ci, nnz * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_av, m.av, nnz * 8, cudaMemcpyHostToDevice));
    CK(cudaDeviceSynchronize());
    printf("upload %.3f s (CSR %.2f GiB, not in solver time)\n", wall() - tu, ((n + 1) * 4.0 + nnz * 12.0) / 1073741824.0);
    double *x = malloc(n * 8);
    double best[5] = { 1e30, 1e30, 1e30, 1e30, 1e30 }, bfirst = 1e30, bref = 1e30;
    for (int r = 0; r < reps; ++r) {
        cudssHandle_t h; cudssConfig_t cfg; cudssData_t dat; cudssMatrix_t A, X, B;
        DK(cudssCreate(&h));
        if (nth > 0 && mtlib) DK(cudssSetThreadingLayer(h, mtlib));
        DK(cudssConfigCreate(&cfg)); DK(cudssDataCreate(h, &dat));
        if (ralg > 0) { cudssReorderingAlg_t ra = (cudssReorderingAlg_t)ralg; DK(cudssConfigSet(cfg, CUDSS_CONFIG_REORDERING_ALG, &ra, sizeof ra)); }
        if (nth > 0) DK(cudssConfigSet(cfg, CUDSS_CONFIG_HOST_NTHREADS, &nth, sizeof nth));
        if (malg >= 0) { cudssMatchingAlg_t ma = (cudssMatchingAlg_t)malg; DK(cudssConfigSet(cfg, CUDSS_CONFIG_MATCHING_ALG, &ma, sizeof ma)); }
        if (irn >= 0) DK(cudssConfigSet(cfg, CUDSS_CONFIG_IR_N_STEPS, &irn, sizeof irn));
        DK(cudssMatrixCreateCsr(&A, n, n, nnz, d_rp, NULL, d_ci, d_av, CUDA_R_32I, CUDA_R_32I, CUDA_R_64F,
                                CUDSS_MTYPE_GENERAL, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO));
        DK(cudssMatrixCreateDn(&B, n, 1, n, d_b, CUDA_R_64F, CUDSS_LAYOUT_COL_MAJOR));
        DK(cudssMatrixCreateDn(&X, n, 1, n, d_x, CUDA_R_64F, CUDSS_LAYOUT_COL_MAJOR));
        const int ph[5] = { CUDSS_PHASE_ANALYSIS, CUDSS_PHASE_FACTORIZATION, CUDSS_PHASE_SOLVE, CUDSS_PHASE_REFACTORIZATION, CUDSS_PHASE_SOLVE };
        double t[5];
        for (int p = 0; p < 5; ++p) {
            int solve = (p == 2 || p == 4);
            if (solve) { CK(cudaMemcpy(d_b, m.b, n * 8, cudaMemcpyHostToDevice)); CK(cudaMemset(d_x, 0, n * 8)); CK(cudaDeviceSynchronize()); }
            double t0 = wall();
            cudssStatus_t s = cudssExecute(h, ph[p], cfg, dat, A, X, B);
            CK(cudaDeviceSynchronize());
            t[p] = wall() - t0;
            mem_mark();
            if (s != CUDSS_STATUS_SUCCESS) { fprintf(stderr, "cuDSS phase %d failed status %d (rep %d)\n", p, (int)s, r); return 8; }
            int info = 0; size_t w; cudssDataGet(h, dat, CUDSS_DATA_INFO, &info, sizeof info, &w);
            if (info) printf("  rep %d phase %d CUDSS_DATA_INFO=%d\n", r, p, info);
            if (p == 0 && r == 0) {
                int64_t est[16] = {0}; cudssDataGet(h, dat, CUDSS_DATA_MEMORY_ESTIMATES, est, sizeof est, &w);
                printf("  memory estimates (bytes): permanent dev %.2f GiB, peak dev %.2f GiB, permanent host %.2f GiB, peak host %.2f GiB\n",
                       est[0] / 1073741824.0, est[1] / 1073741824.0, est[2] / 1073741824.0, est[3] / 1073741824.0);
            }
            if (p == 1 && r == 0) {
                int64_t lunnz = 0; cudssDataGet(h, dat, CUDSS_DATA_LU_NNZ, &lunnz, sizeof lunnz, &w);
                int npiv = 0; cudssDataGet(h, dat, CUDSS_DATA_NPIVOTS, &npiv, sizeof npiv, &w);
                int64_t fl = 0; cudssStatus_t fs = cudssDataGet(h, dat, CUDSS_DATA_FLOPS, &fl, sizeof fl, &w);
                printf("  LU nnz %lld  npivots %d  flops %s%.3e\n", (long long)lunnz, npiv, fs == CUDSS_STATUS_SUCCESS ? "" : "(n/a) ", (double)fl);
            }
            if (solve) { CK(cudaMemcpy(x, d_x, n * 8, cudaMemcpyDeviceToHost)); printf("  rep %d phase %d relres %.3e\n", r, p, relres(&m, x)); }
        }
        printf("REP %d analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f | peak used %.2f GiB\n",
               r, t[0], t[1], t[2], t[3], t[4], t[0] + t[1] + t[2], t[3] + t[4], g_peak_used / 1073741824.0);
        fflush(stdout);
        for (int p = 0; p < 5; ++p) if (t[p] < best[p]) best[p] = t[p];
        if (t[0] + t[1] + t[2] < bfirst) bfirst = t[0] + t[1] + t[2];
        if (t[3] + t[4] < bref) bref = t[3] + t[4];
        cudssMatrixDestroy(A); cudssMatrixDestroy(B); cudssMatrixDestroy(X);
        cudssDataDestroy(h, dat); cudssConfigDestroy(cfg); cudssDestroy(h);
    }
    printf("BEST analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f | peak used (after phases) %.2f GiB\n",
           best[0], best[1], best[2], best[3], best[4], bfirst, bref, g_peak_used / 1073741824.0);
    return 0;
}
