// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
/* Merge the distributed COO blocks written by the JOREK export patch (one file
 * per MPI rank, one-based, duplicates allowed) into one CSR file.
 * Input:  int64 n, int64 nnz_loc, int32 irn[nnz], int32 jcn[nnz], double val[nnz]
 * Output: int64 n, int64 nnz, int32 rp[n+1], int32 ci[nnz], double av[nnz], double b[n]
 * The output is zero-based with sorted columns and summed duplicates; b = A * ones
 * is used by every driver to compute the residual.
 * Usage: coo2csr out.csr in_r0.coo [in_r1.coo ...] */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static void die(const char *m) { fprintf(stderr, "coo2csr: %s\n", m); exit(2); }

typedef struct { int32_t c; double v; } cv_t;
static int cmp(const void *a, const void *b) {
    int32_t x = ((const cv_t *)a)->c, y = ((const cv_t *)b)->c;
    return (x > y) - (x < y);
}

int main(int argc, char **argv) {
    if (argc < 3) die("usage: coo2csr out.csr in.coo...");
    int nf = argc - 2;
    int64_t n = -1, tot = 0;
    for (int f = 0; f < nf; ++f) {
        FILE *fp = fopen(argv[2 + f], "rb"); if (!fp) die(argv[2 + f]);
        int64_t h[2]; if (fread(h, 8, 2, fp) != 2) die("header");
        if (n < 0) n = h[0]; else if (n != h[0]) die("n mismatch");
        tot += h[1]; fclose(fp);
    }
    int32_t *I = malloc(tot * 4), *J = malloc(tot * 4); double *V = malloc(tot * 8);
    if (!I || !J || !V) die("oom");
    int64_t off = 0;
    for (int f = 0; f < nf; ++f) {
        FILE *fp = fopen(argv[2 + f], "rb"); int64_t h[2];
        if (fread(h, 8, 2, fp) != 2) die("header");
        if (fread(I + off, 4, h[1], fp) != (size_t)h[1] || fread(J + off, 4, h[1], fp) != (size_t)h[1] ||
            fread(V + off, 8, h[1], fp) != (size_t)h[1]) die("short read");
        off += h[1]; fclose(fp);
    }
    int64_t *cnt = calloc(n + 1, 8);
    for (int64_t k = 0; k < tot; ++k) {
        if (I[k] < 1 || I[k] > n || J[k] < 1 || J[k] > n) die("index out of range");
        cnt[I[k]]++;
    }
    for (int64_t i = 0; i < n; ++i) cnt[i + 1] += cnt[i];   /* cnt[i] = start of row i */
    cv_t *row = malloc(tot * sizeof(cv_t)); int64_t *pos = malloc(n * 8);
    memcpy(pos, cnt, n * 8);
    for (int64_t k = 0; k < tot; ++k) { int64_t i = I[k] - 1; row[pos[i]].c = J[k] - 1; row[pos[i]].v = V[k]; pos[i]++; }
    free(I); free(J); free(V); free(pos);
    int32_t *rp = malloc((n + 1) * 4); int64_t nz = 0;
    for (int64_t i = 0; i < n; ++i) {
        int64_t a = cnt[i], b = cnt[i + 1];
        qsort(row + a, b - a, sizeof(cv_t), cmp);
        rp[i] = (int32_t)nz;
        for (int64_t k = a; k < b; ++k) {
            if (nz > rp[i] && row[nz - 1].c == row[k].c) row[nz - 1].v += row[k].v;
            else row[nz++] = row[k];
        }
    }
    rp[n] = (int32_t)nz;
    if (nz > INT32_MAX) die("nnz too large for int32");
    int32_t *ci = malloc(nz * 4); double *av = malloc(nz * 8), *bb = calloc(n, 8);
    int64_t ndiag = 0;
    for (int64_t i = 0; i < n; ++i)
        for (int64_t k = rp[i]; k < rp[i + 1]; ++k) {
            ci[k] = row[k].c; av[k] = row[k].v; bb[i] += av[k]; if (ci[k] == i) ndiag++;
        }
    FILE *fo = fopen(argv[1], "wb"); if (!fo) die(argv[1]);
    int64_t h[2] = { n, nz };
    fwrite(h, 8, 2, fo); fwrite(rp, 4, n + 1, fo); fwrite(ci, 4, nz, fo); fwrite(av, 8, nz, fo); fwrite(bb, 8, n, fo);
    if (fclose(fo)) die("write failed");
    printf("coo2csr: %s n=%lld coo_entries=%lld csr_nnz=%lld nnz/row=%.1f diag_present=%lld files=%d\n",
           argv[1], (long long)n, (long long)tot, (long long)nz, (double)nz / n, (long long)ndiag, nf);
    return 0;
}
