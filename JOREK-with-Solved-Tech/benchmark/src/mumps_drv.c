// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Standalone MUMPS driver for a matrix exported from JOREK.
 *
 * MUMPS runs with its library defaults: the driver only describes the matrix
 * (unsymmetric, PAR=1, centralized assembled input on the host). No ICNTL is
 * changed unless MUMPS_ICNTL is set, e.g. MUMPS_ICNTL="7=5,14=50"; every
 * override is printed. With ICNTL(18)=3 each rank reads its own row block and
 * the input is distributed.
 *
 * Each repetition: init -> analysis (JOB=1) -> factorization (JOB=2) ->
 * solve (JOB=3) -> refactorization with the same values (JOB=2) -> solve.
 * Wall times with MPI_Barrier around each phase; file reading is not timed.
 * Residual ||b-Ax||/||b|| with b = A*ones from the matrix file.
 *
 * Usage: mpirun -n P mumps_drv matrix.csr reps */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <mpi.h>
#include "dmumps_c.h"
#define ICNTL(I) icntl[(I)-1]
#define INFOG(I) infog[(I)-1]
#define RINFOG(I) rinfog[(I)-1]

static int n_ovr = 0, ovr_i[60], ovr_v[60];

static void parse_overrides(void) {
    const char *s = getenv("MUMPS_ICNTL");
    while (s && *s) {
        int i, v, used;
        if (sscanf(s, "%d=%d%n", &i, &v, &used) != 2 || i < 1 || i > 60) { fprintf(stderr, "bad MUMPS_ICNTL near '%s'\n", s); exit(1); }
        ovr_i[n_ovr] = i; ovr_v[n_ovr++] = v;
        s += used; while (*s == ',' || *s == ' ') ++s;
    }
}

static int override_of(int i) {
    int v = -1000000;
    for (int k = 0; k < n_ovr; ++k) if (ovr_i[k] == i) v = ovr_v[k];
    return v;
}

int main(int argc, char **argv) {
    int prov; MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &prov);
    int rank, size; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (argc < 3) { if (!rank) fprintf(stderr, "usage: mumps_drv m.csr reps\n"); MPI_Finalize(); return 1; }
    int reps = atoi(argv[2]);
    parse_overrides();
    int dist = override_of(18) == 3;
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror(argv[1]); MPI_Abort(MPI_COMM_WORLD, 2); }
    int64_t h[2]; if (fread(h, 8, 2, f) != 2) MPI_Abort(MPI_COMM_WORLD, 3);
    int64_t n = h[0], nnz = h[1];
    /* Rows this rank holds: a row block when distributed, everything on rank 0 otherwise. */
    int64_t r0 = dist ? n * rank / size : 0, r1 = dist ? n * (rank + 1) / size : (rank ? 0 : n), nr = r1 - r0;
    int32_t *rp = malloc((nr + 1) * 4);
    fseeko(f, 16 + r0 * 4, SEEK_SET); if (fread(rp, 4, nr + 1, f) != (size_t)nr + 1) MPI_Abort(MPI_COMM_WORLD, 4);
    int64_t k0 = rp[0], nl = rp[nr] - rp[0];
    MUMPS_INT *irn = malloc((nl ? nl : 1) * sizeof(MUMPS_INT)), *jcn = malloc((nl ? nl : 1) * sizeof(MUMPS_INT));
    double *a = malloc((nl ? nl : 1) * 8);
    int32_t *ci = malloc((nl ? nl : 1) * 4);
    fseeko(f, 16 + (n + 1) * 4 + k0 * 4, SEEK_SET); if (fread(ci, 4, nl, f) != (size_t)nl) MPI_Abort(MPI_COMM_WORLD, 4);
    fseeko(f, 16 + (n + 1) * 4 + nnz * 4 + k0 * 8, SEEK_SET); if (fread(a, 8, nl, f) != (size_t)nl) MPI_Abort(MPI_COMM_WORLD, 4);
    for (int64_t i = 0; i < nr; ++i)
        for (int64_t k = rp[i] - k0; k < rp[i + 1] - k0; ++k) { irn[k] = (MUMPS_INT)(r0 + i + 1); jcn[k] = ci[k] + 1; }
    double *b = malloc(n * 8), *x = malloc(n * 8);
    fseeko(f, 16 + (n + 1) * 4 + nnz * 12, SEEK_SET); if (fread(b, 8, n, f) != (size_t)n) MPI_Abort(MPI_COMM_WORLD, 4);
    fclose(f);
    double bn2 = 0; for (int64_t i = 0; i < n; ++i) bn2 += b[i] * b[i];
    if (!rank) {
        printf("matrix %s n=%lld nnz=%lld ranks=%d reps=%d input=%s MUMPS_ICNTL=%s mumps=%s\n", argv[1], (long long)n, (long long)nnz,
               size, reps, dist ? "distributed" : "centralized", getenv("MUMPS_ICNTL") ? getenv("MUMPS_ICNTL") : "(library defaults)",
               MUMPS_VERSION);
    }

    double best[5] = { 1e30, 1e30, 1e30, 1e30, 1e30 }, bfirst = 1e30, bref = 1e30;
    for (int r = 0; r < reps; ++r) {
        DMUMPS_STRUC_C id; memset(&id, 0, sizeof id);
        id.comm_fortran = (MUMPS_INT)MPI_Comm_c2f(MPI_COMM_WORLD); id.par = 1; id.sym = 0; id.job = -1; dmumps_c(&id);
        if (r == 0 && !rank)
            printf("  defaults after JOB=-1: ICNTL(7)=%d ICNTL(8)=%d ICNTL(14)=%d ICNTL(18)=%d ICNTL(35)=%d ICNTL(4)=%d\n",
                   id.ICNTL(7), id.ICNTL(8), id.ICNTL(14), id.ICNTL(18), id.ICNTL(35), id.ICNTL(4));
        for (int k = 0; k < n_ovr; ++k) id.icntl[ovr_i[k] - 1] = ovr_v[k];
        id.n = (MUMPS_INT)n;
        if (dist) { id.nnz_loc = nl; id.irn_loc = irn; id.jcn_loc = jcn; id.a_loc = a; }
        else if (!rank) { id.nnz = nl; id.irn = irn; id.jcn = jcn; id.a = a; }
        double t[5];
        const int jobs[5] = { 1, 2, 3, 2, 3 };
        for (int p = 0; p < 5; ++p) {
            if (jobs[p] == 3 && !rank) { memcpy(x, b, n * 8); id.rhs = x; }
            id.job = jobs[p];
            MPI_Barrier(MPI_COMM_WORLD); double t0 = MPI_Wtime();
            dmumps_c(&id);
            MPI_Barrier(MPI_COMM_WORLD); t[p] = MPI_Wtime() - t0;
            if (id.INFOG(1) < 0) {
                if (!rank) fprintf(stderr, "MUMPS job %d error INFOG(1)=%d INFOG(2)=%d\n", jobs[p], id.INFOG(1), id.INFOG(2));
                MPI_Abort(MPI_COMM_WORLD, 5);
            }
            if (jobs[p] == 3) {   /* residual: broadcast the solution, each rank checks the rows it holds */
                MPI_Bcast(x, (int)n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                double s = 0;
                for (int64_t i = 0; i < nr; ++i) {
                    double ax = 0;
                    for (int64_t k = rp[i] - k0; k < rp[i + 1] - k0; ++k) ax += a[k] * x[ci[k]];
                    double d = b[r0 + i] - ax; s += d * d;
                }
                double S; MPI_Allreduce(&s, &S, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                if (!rank) printf("  rep %d phase %d relres %.3e\n", r, p, sqrt(S / bn2));
            }
        }
        if (!rank) {
            printf("REP %d analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f\n",
                   r, t[0], t[1], t[2], t[3], t[4], t[0] + t[1] + t[2], t[3] + t[4]);
            printf("  INFOG(7) ordering used=%d  RINFOG(3) flops=%.3e  INFOG(29) factor entries=%lld  INFOG(21) max MB/proc=%d  INFOG(22) total MB=%d\n",
                   id.INFOG(7), id.RINFOG(3), (long long)id.INFOG(29), id.INFOG(21), id.INFOG(22));
            fflush(stdout);
        }
        for (int p = 0; p < 5; ++p) if (t[p] < best[p]) best[p] = t[p];
        if (t[0] + t[1] + t[2] < bfirst) bfirst = t[0] + t[1] + t[2];
        if (t[3] + t[4] < bref) bref = t[3] + t[4];
        id.job = -2; dmumps_c(&id);
    }
    if (!rank) printf("BEST analysis %.3f factor %.3f solve %.3f refactor %.3f resolve %.3f | first %.3f refac+solve %.3f\n",
                      best[0], best[1], best[2], best[3], best[4], bfirst, bref);
    MPI_Finalize();
    return 0;
}
