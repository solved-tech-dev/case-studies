// SPDX-License-Identifier: GPL-3.0-or-later
#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <dlfcn.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    int32_t row;
    int32_t col;
    double value;
} real_entry;

static int64_t matrix_n, matrix_nnz;
static int64_t *pointer64;
static int32_t *index32;
static double *matrix_values;
int run_pangulu(int64_t, int64_t, const int64_t *, const int32_t *,
                const double *, const double *, double *);

static double wall_time(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1.0e-9 * (double)ts.tv_nsec;
}

static int compare_col(const void *left, const void *right)
{
    const real_entry *a = left, *b = right;
    if (a->col != b->col) return a->col < b->col ? -1 : 1;
    if (a->row != b->row) return a->row < b->row ? -1 : 1;
    return 0;
}

void ca_gpu_cleanup(void)
{
    free(pointer64);
    free(index32);
    free(matrix_values);
    pointer64 = NULL;
    index32 = NULL;
    matrix_values = NULL;
    matrix_n = matrix_nnz = 0;
}

int ca_gpu_capture(int n, int64_t input_nnz, intptr_t irn_address,
                   intptr_t jcn_address, intptr_t values_address, int sym)
{
    const int *irn = (const int *)irn_address;
    const int *jcn = (const int *)jcn_address;
    const double *values = (const double *)values_address;
    int64_t capacity, p, count = 0, unique = 0;
    real_entry *entries;
    double started = wall_time();
    ca_gpu_cleanup();
    if (n <= 0 || input_nnz <= 0 || !irn || !jcn || !values) return -102;
    if ((uint64_t)input_nnz > SIZE_MAX / (2 * sizeof(*entries))) return -102;
    capacity = sym == 0 ? input_nnz : 2 * input_nnz;
    entries = malloc((size_t)capacity * sizeof(*entries));
    if (!entries) return -100;
    for (p = 0; p < input_nnz; ++p) {
        int row = irn[p] - 1, col = jcn[p] - 1;
        if (row < 0 || row >= n || col < 0 || col >= n) {
            free(entries);
            return -103;
        }
        entries[count++] = (real_entry){row, col, values[p]};
        if (sym != 0 && row != col)
            entries[count++] = (real_entry){col, row, values[p]};
    }
    qsort(entries, (size_t)count, sizeof(*entries),
          compare_col);
    for (p = 0; p < count; ++p) {
        if (unique && entries[p].row == entries[unique - 1].row &&
            entries[p].col == entries[unique - 1].col)
            entries[unique - 1].value += entries[p].value;
        else
            entries[unique++] = entries[p];
    }
    pointer64 = calloc((size_t)n + 1, sizeof(*pointer64));
    matrix_values = malloc((size_t)unique * sizeof(*matrix_values));
    if (!pointer64 || !matrix_values) {
        free(entries); ca_gpu_cleanup(); return -100;
    }
    index32 = malloc((size_t)unique * sizeof(*index32));
    if (!index32) { free(entries); ca_gpu_cleanup(); return -100; }
    for (p = 0; p < unique; ++p) {
        ++pointer64[entries[p].col + 1];
        index32[p] = entries[p].row;
        matrix_values[p] = entries[p].value;
    }
    for (p = 0; p < n; ++p) pointer64[p + 1] += pointer64[p];
    free(entries);
    matrix_n = n;
    matrix_nnz = unique;
    printf("[PanguLU] CSC n=%d nnz=%" PRId64 " prepare_seconds=%.6f\n",
           n, matrix_nnz, wall_time() - started);
    return 0;
}

static int validate_solution(const double *rhs, const double *solution,
                             double *relative)
{
    int64_t i, p;
    double norm_b = 0.0, norm_r = 0.0;
    double *residual = malloc((size_t)matrix_n * sizeof(*residual));
    if (!residual) return -100;
    for (i = 0; i < matrix_n; ++i) residual[i] = -rhs[i];
    for (i = 0; i < matrix_n; ++i)
        for (p = pointer64[i]; p < pointer64[i + 1]; ++p)
            residual[index32[p]] += matrix_values[p] * solution[i];
    for (i = 0; i < matrix_n; ++i) {
        norm_b += rhs[i] * rhs[i];
        norm_r += residual[i] * residual[i];
    }
    free(residual);
    *relative = norm_b > 0.0 ? sqrt(norm_r / norm_b) : sqrt(norm_r);
    return 0;
}

int ca_gpu_solve(int n, int nrhs, intptr_t rhs_address)
{
    double *rhs = (double *)rhs_address;
    if (!pointer64 || n != matrix_n || nrhs != 1 || !rhs) return -104;
    double *solution = malloc((size_t)n * sizeof(*solution));
    if (!solution) return -100;
    double residual = NAN;
    int rc = run_pangulu(n, matrix_nnz, pointer64, index32, matrix_values, rhs, solution);
    if (!rc) rc = validate_solution(rhs, solution, &residual);
    if (!rc && (!isfinite(residual) || residual > 1.e-8)) rc = -108;
    printf("[PanguLU] n=%d nnz=%" PRId64 " relative_residual=%.12e status=%d\n",
           n, matrix_nnz, residual, rc);
    if (!rc) memcpy(rhs, solution, (size_t)n * sizeof(*solution));
    free(solution);
    return rc;
}
