// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Standalone Intel MKL PARDISO driver for a matrix exported from JOREK.
 *
 * PARDISO runs with the defaults pardisoinit() sets for a real unsymmetric
 * matrix (mtype=11). The matrix is converted to one-based CSR in memory (not
 * timed), so no iparm entry has to change for the index base. No iparm is
 * changed unless PARDISO_IPARM is set, using the one-based numbering of the
 * MKL documentation, e.g. PARDISO_IPARM="2=3,8=0"; every override is printed.
 * The thread count is MKL's default unless MKL_NUM_THREADS is set.
 *
 * Each repetition: analysis (phase 11) -> factorization (22) -> solve (33) ->
 * refactorization with the same values (22) -> solve (33).
 *
 * Usage: pardiso_drv matrix.csr reps */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "mkl.h"

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pardiso_drv m.csr reps\n"); return 1; }
    int reps = atoi(argv[2]);
    int n_ovr = 0, ovr_i[64], ovr_v[64];
    for (const char *s = getenv("PARDISO_IPARM"); s && *s;) {
        int i, v, used;
        if (sscanf(s, "%d=%d%n", &i, &v, &used) != 2 || i < 1 || i > 64) { fprintf(stderr, "bad PARDISO_IPARM near '%s'\n", s); return 1; }
        ovr_i[n_ovr] = i; ovr_v[n_ovr++] = v;
        s += used; while (*s == ',' || *s == ' ') ++s;
    }
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror(argv[1]); return 2; }
    int64_t h[2]; if (fread(h, 8, 2, f) != 2) return 3;
    MKL_INT n = (MKL_INT)h[0]; int64_t nnz = h[1];
    MKL_INT *rp = malloc((n + 1) * sizeof(MKL_INT)), *ci = malloc(nnz * sizeof(MKL_INT));
    double *a = malloc(nnz * 8), *b = malloc(n * 8), *x = malloc(n * 8);
    if (fread(rp, 4, n + 1, f) != (size_t)n + 1 || fread(ci, 4, nnz, f) != (size_t)nnz ||
        fread(a, 8, nnz, f) != (size_t)nnz || fread(b, 8, n, f) != (size_t)n) { fprintf(stderr, "short read\n"); return 4; }
    fclose(f);
    for (MKL_INT i = 0; i <= n; ++i) rp[i] += 1;
    for (int64_t k = 0; k < nnz; ++k) ci[k] += 1;
    double bn2 = 0; for (MKL_INT i = 0; i < n; ++i) bn2 += b[i] * b[i];
    MKLVersion ver;
    mkl_get_version(&ver);
    printf("matrix %s n=%d nnz=%lld threads=%d reps=%d PARDISO_IPARM=%s mkl=%d.%d\n", argv[1], (int)n, (long long)nnz,
           mkl_get_max_threads(), reps, getenv("PARDISO_IPARM") ? getenv("PARDISO_IPARM") : "(pardisoinit defaults)",
           ver.MajorVersion, ver.UpdateVersion);   /* oneMKL 2026.2 is major 2026, update 2 */
    double best[5] = { 1e30, 1e30, 1e30, 1e30, 1e30 }, bfirst = 1e30, bref = 1e30;
    for (int r = 0; r < reps; ++r) {
        void *pt[64]; MKL_INT iparm[64]; memset(pt, 0, sizeof pt);
        MKL_INT mtype = 11, maxfct = 1, mnum = 1, nrhs = 1, msglvl = 0, error = 0, phase, idum;
        pardisoinit(pt, &mtype, iparm);
        for (int k = 0; k < n_ovr; ++k) iparm[ovr_i[k] - 1] = ovr_v[k];
        if (r == 0)
            printf("  iparm (one-based): (2) ordering=%d (8) refinement steps=%d (10) pivot perturbation=%d (11) scaling=%d (13) matching=%d (24) factorization=%d (35) base=%d\n",
                   (int)iparm[1], (int)iparm[7], (int)iparm[9], (int)iparm[10], (int)iparm[12], (int)iparm[23], (int)iparm[34]);
        const MKL_INT phases[5] = { 11, 22, 33, 22, 33 };
        double t[5];
        for (int p = 0; p < 5; ++p) {
            phase = phases[p];
            double t0 = omp_get_wtime();
            pardiso(pt, &maxfct, &mnum, &mtype, &phase, &n, a, rp, ci, &idum, &nrhs, iparm, &msglvl, b, x, &error);
            t[p] = omp_get_wtime() - t0;
            if (error) { fprintf(stderr, "PARDISO phase %d error %d\n", (int)phase, (int)error); return 5; }
            if (phase == 33) {
                double s = 0;
#pragma omp parallel for reduction(+:s)
                for (MKL_INT i = 0; i < n; ++i) {
                    double ax = 0; for (MKL_INT k = rp[i] - 1; k < rp[i + 1] - 1; ++k) ax += a[k] * x[ci[k] - 1];
                    double d = b[i] - ax; s += d * d;
                }
                printf("  rep %d phase %d relres %.3e  refinement steps done=%d perturbed pivots=%d\n", r, p, sqrt(s / bn2), (int)iparm[6], (int)iparm[13]);
            }
        }
        printf("REP %d analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f\n",
               r, t[0], t[1], t[2], t[3], t[4], t[0] + t[1] + t[2], t[3] + t[4]);
        printf("  factor nnz(18)=%lld  peak analysis KB(15)=%lld  perm KB(16)=%lld  factor KB(17)=%lld\n",
               (long long)iparm[17], (long long)iparm[14], (long long)iparm[15], (long long)iparm[16]);
        fflush(stdout);
        for (int p = 0; p < 5; ++p) if (t[p] < best[p]) best[p] = t[p];
        if (t[0] + t[1] + t[2] < bfirst) bfirst = t[0] + t[1] + t[2];
        if (t[3] + t[4] < bref) bref = t[3] + t[4];
        phase = -1;
        pardiso(pt, &maxfct, &mnum, &mtype, &phase, &n, a, rp, ci, &idum, &nrhs, iparm, &msglvl, b, x, &error);
    }
    printf("BEST analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f\n",
           best[0], best[1], best[2], best[3], best[4], bfirst, bref);
    return 0;
}
