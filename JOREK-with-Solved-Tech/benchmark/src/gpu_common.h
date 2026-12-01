// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Shared by the GPU drivers: CSR file reader, host residual, timer, device memory high-water mark. */
#pragma once
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <cuda_runtime.h>

typedef struct { int64_t n, nnz; int32_t *rp, *ci; double *av, *b; } csr_t;

static void read_csr(const char *p, csr_t *m) {
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(2); }
    int64_t h[2]; if (fread(h, 8, 2, f) != 2) exit(3);
    m->n = h[0]; m->nnz = h[1];
    m->rp = malloc((m->n + 1) * 4); m->ci = malloc(m->nnz * 4); m->av = malloc(m->nnz * 8); m->b = malloc(m->n * 8);
    if (fread(m->rp, 4, m->n + 1, f) != (size_t)m->n + 1 || fread(m->ci, 4, m->nnz, f) != (size_t)m->nnz ||
        fread(m->av, 8, m->nnz, f) != (size_t)m->nnz || fread(m->b, 8, m->n, f) != (size_t)m->n) { fprintf(stderr, "short read %s\n", p); exit(4); }
    fclose(f);
}

static double wall(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* ||b - A x||_2 / ||b||_2 on the host CSR; NaN if the solution has non-finite entries */
static double relres(const csr_t *m, const double *x) {
    double s = 0, bn = 0; int bad = 0;
#pragma omp parallel for reduction(+:s,bn,bad)
    for (int64_t i = 0; i < m->n; ++i) {
        double ax = 0; for (int64_t k = m->rp[i]; k < m->rp[i + 1]; ++k) ax += m->av[k] * x[m->ci[k]];
        double d = m->b[i] - ax; s += d * d; bn += m->b[i] * m->b[i];
        if (!isfinite(x[i])) bad++;
    }
    return bad ? NAN : sqrt(s / bn);
}

static size_t g_base_used = 0, g_peak_used = 0;
static void mem_mark(void) {
    size_t fr, tot; cudaMemGetInfo(&fr, &tot);
    size_t used = tot - fr; if (used > g_peak_used) g_peak_used = used;
}
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s: %s\n", #x, cudaGetErrorString(e_)); exit(9); } } while (0)
