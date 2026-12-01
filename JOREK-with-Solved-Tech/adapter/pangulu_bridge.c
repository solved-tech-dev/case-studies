// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
// JOREK harmonic-family COO matrix to PanguLU adapter: CSC conversion, factorization, reuse and solve.
#define _POSIX_C_SOURCE 200809L

#include "pangulu_bridge.h"

#include "pangulu.h"
#include <cuda_runtime_api.h>
#include <cusparse.h>
#include <omp.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

struct jorek_pangulu_state {
    pangulu_handle_t handle;
    pangulu_matrix_t matrix;
    int32_t gpu_index;
    int reuse_l2;
    int64_t n, csc_nnz;
    int64_t *d_col_ptr;   /* CSC arrays on the GPU, referenced by the PanguLU matrix */
    int32_t *d_row_ind;
    double *d_values;
    /* COO structure of the last full factorization and the COO entry behind every CSC slot */
    int cache_valid, idx_bytes, gpu_gather;
    int32_t indexing;
    int64_t coo_nnz;
    void *coo_row, *coo_col;
    int32_t *perm;        /* COO indices sorted by CSC slot */
    int64_t *slot_ptr;    /* start of each CSC slot in perm (host summation of duplicates) */
    double *h_stage;      /* host CSC values (host summation of duplicates) */
    int32_t *d_perm;      /* perm on the GPU (no duplicates) */
    double *d_coo_values;
    cusparseHandle_t sparse;
};

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1.0e-9 * (double)ts.tv_nsec;
}

static int pangulu_ok(pangulu_status_t status, const char *what)
{
    if (status == PANGULU_STATUS_SUCCESS) return 1;
    fprintf(stderr, "PanguLU %s failed with status %d\n", what, (int)status);
    return 0;
}

static int cuda_ok(cudaError_t error, const char *what)
{
    if (error == cudaSuccess) return 1;
    fprintf(stderr, "CUDA %s failed: %s\n", what, cudaGetErrorString(error));
    return 0;
}

/* PANGULU_REORDERING_METHOD and PANGULU_REUSE_LEVEL accept L0, L1, L2 (or 0, 1, 2). */
static pangulu_config_value_t env_level(const char *name, pangulu_config_value_t fallback)
{
    const char *v = getenv(name);
    if (v == NULL || v[0] == '\0') return fallback;
    if (strcmp(v, "L0") == 0 || strcmp(v, "0") == 0) return L0;
    if (strcmp(v, "L1") == 0 || strcmp(v, "1") == 0) return L1;
    if (strcmp(v, "L2") == 0 || strcmp(v, "2") == 0) return L2;
    fprintf(stderr, "PANGULU bridge: ignoring %s=%s\n", name, v);
    return fallback;
}

static void free_matrix(struct jorek_pangulu_state *s)
{
    if (s->matrix != NULL) pangulu_matrix_destroy(s->matrix);
    cudaFree(s->d_col_ptr); cudaFree(s->d_row_ind); cudaFree(s->d_values);
    s->matrix = NULL;
    s->d_col_ptr = NULL; s->d_row_ind = NULL; s->d_values = NULL;
    s->n = 0; s->csc_nnz = 0;
}

static void free_cache(struct jorek_pangulu_state *s)
{
    free(s->coo_row); free(s->coo_col); free(s->perm); free(s->slot_ptr); free(s->h_stage);
    cudaFree(s->d_perm); cudaFree(s->d_coo_values);
    s->coo_row = s->coo_col = NULL; s->perm = NULL; s->slot_ptr = NULL; s->h_stage = NULL;
    s->d_perm = NULL; s->d_coo_values = NULL;
    s->cache_valid = 0;
}

/* A new structure needs a new handle: PanguLU keeps the analysis of the previous matrix. */
static int create_handle(struct jorek_pangulu_state *s)
{
    static int announced = 0;
    pangulu_config_value_t reorder = env_level("PANGULU_REORDERING_METHOD", L0);
    pangulu_config_value_t reuse = env_level("PANGULU_REUSE_LEVEL", L2);
    pangulu_status_t st = pangulu_create(s->gpu_index, &s->handle);
    if (!pangulu_ok(st, "create")) { s->handle = NULL; return (int)st; }
    st = pangulu_config_set(s->handle, PANGULU_REORDERING_METHOD, reorder);
    if (pangulu_ok(st, "config_set(reordering)"))
        st = pangulu_config_set(s->handle, PANGULU_REUSE_LEVEL, reuse);
    if (!pangulu_ok(st, "config_set")) {
        pangulu_destroy(s->handle);
        s->handle = NULL;
        return (int)st;
    }
    s->reuse_l2 = (reuse == L2);
    if (!announced) {
        fprintf(stderr, "PANGULU bridge: config reordering=L%d reuse=L%d\n", (int)reorder, (int)reuse);
        announced = 1;
    }
    return 0;
}

static int64_t idx_at(const void *a, int bytes, int64_t i)
{
    return bytes == 8 ? ((const int64_t *)a)[i] : (int64_t)((const int32_t *)a)[i];
}

static int equal_par(const void *a, const void *b, size_t bytes)
{
    int diff = 0, nt = omp_get_max_threads();
    #pragma omp parallel for reduction(|:diff) schedule(static)
    for (int t = 0; t < nt; ++t) {
        size_t lo = bytes * (size_t)t / (size_t)nt, hi = bytes * (size_t)(t + 1) / (size_t)nt;
        if (hi > lo && memcmp((const char *)a + lo, (const char *)b + lo, hi - lo) != 0) diff = 1;
    }
    return !diff;
}

static void copy_par(void *dst, const void *src, size_t bytes)
{
    int nt = omp_get_max_threads();
    #pragma omp parallel for schedule(static)
    for (int t = 0; t < nt; ++t) {
        size_t lo = bytes * (size_t)t / (size_t)nt, hi = bytes * (size_t)(t + 1) / (size_t)nt;
        if (hi > lo) memcpy((char *)dst + lo, (const char *)src + lo, hi - lo);
    }
}

/* Builds CSC from COO with OpenMP: per-thread column counts, stable bucketing, stable insertion sort
 * by row inside each column, duplicates summed in COO order. Entries outside [0, n) are dropped.
 * Also returns perm (COO index of every kept entry in CSC order) and slot_ptr (start of each CSC
 * slot in perm), so later calls with the same structure only need the new values. */
static int build_csc(int64_t n, int64_t nnz, const void *row, const void *col, const double *val,
                     int32_t base, int bytes, int64_t **col_ptr_o, int32_t **row_ind_o, double **csc_val_o,
                     int32_t **perm_o, int64_t **slot_ptr_o, int64_t *csc_nnz_o, int64_t *kept_o)
{
    int nt = omp_get_max_threads();
    int64_t *hist = calloc((size_t)nt * (size_t)n, sizeof(int64_t));
    int64_t *start = malloc(((size_t)n + 1) * sizeof(int64_t));
    int64_t *unique = malloc(((size_t)n + 1) * sizeof(int64_t));
    int64_t *col_ptr = NULL, *slot_ptr = NULL, kept, csc_nnz;
    int32_t *perm = NULL, *row_ind = NULL;
    double *csc_val = NULL;
    if (!hist || !start || !unique) goto fail;

    #pragma omp parallel num_threads(nt)
    {
        int t = omp_get_thread_num();
        int64_t *h = hist + (size_t)t * (size_t)n;
        for (int64_t i = nnz * t / nt; i < nnz * (t + 1) / nt; ++i) {
            int64_t r = idx_at(row, bytes, i) - base, c = idx_at(col, bytes, i) - base;
            if (c >= 0 && c < n && r >= 0 && r < n) ++h[c];
        }
    }
    start[0] = 0;
    for (int64_t c = 0; c < n; ++c) {
        int64_t sum = 0;
        for (int t = 0; t < nt; ++t) sum += hist[(size_t)t * (size_t)n + c];
        start[c + 1] = start[c] + sum;
    }
    kept = start[n];
    #pragma omp parallel for schedule(static)
    for (int64_t c = 0; c < n; ++c) {
        int64_t off = start[c];
        for (int t = 0; t < nt; ++t) {
            int64_t k = hist[(size_t)t * (size_t)n + c];
            hist[(size_t)t * (size_t)n + c] = off;
            off += k;
        }
    }
    perm = malloc((size_t)(kept > 0 ? kept : 1) * sizeof(int32_t));
    if (!perm) goto fail;
    #pragma omp parallel num_threads(nt)
    {
        int t = omp_get_thread_num();
        int64_t *h = hist + (size_t)t * (size_t)n;
        for (int64_t i = nnz * t / nt; i < nnz * (t + 1) / nt; ++i) {
            int64_t r = idx_at(row, bytes, i) - base, c = idx_at(col, bytes, i) - base;
            if (c >= 0 && c < n && r >= 0 && r < n) perm[h[c]++] = (int32_t)i;
        }
    }
    free(hist); hist = NULL;

    #pragma omp parallel for schedule(dynamic, 512)
    for (int64_t c = 0; c < n; ++c) {
        int64_t s = start[c], e = start[c + 1], u = 0;
        for (int64_t i = s + 1; i < e; ++i) {
            int32_t p = perm[i];
            int64_t r = idx_at(row, bytes, p), j = i - 1;
            while (j >= s && idx_at(row, bytes, perm[j]) > r) { perm[j + 1] = perm[j]; --j; }
            perm[j + 1] = p;
        }
        for (int64_t i = s; i < e; ++i)
            if (i == s || idx_at(row, bytes, perm[i]) != idx_at(row, bytes, perm[i - 1])) ++u;
        unique[c] = u;
    }
    col_ptr = malloc(((size_t)n + 1) * sizeof(int64_t));
    if (!col_ptr) goto fail;
    col_ptr[0] = 0;
    for (int64_t c = 0; c < n; ++c) col_ptr[c + 1] = col_ptr[c] + unique[c];
    csc_nnz = col_ptr[n];
    row_ind = malloc((size_t)(csc_nnz > 0 ? csc_nnz : 1) * sizeof(int32_t));
    csc_val = malloc((size_t)(csc_nnz > 0 ? csc_nnz : 1) * sizeof(double));
    slot_ptr = malloc(((size_t)csc_nnz + 1) * sizeof(int64_t));
    if (!row_ind || !csc_val || !slot_ptr) goto fail;

    #pragma omp parallel for schedule(dynamic, 512)
    for (int64_t c = 0; c < n; ++c) {
        int64_t i = start[c], e = start[c + 1], w = col_ptr[c];
        while (i < e) {
            int64_t r = idx_at(row, bytes, perm[i]);
            double sum = val[perm[i]];
            slot_ptr[w] = i++;
            while (i < e && idx_at(row, bytes, perm[i]) == r) sum += val[perm[i++]];
            row_ind[w] = (int32_t)(r - base);
            csc_val[w++] = sum;
        }
    }
    slot_ptr[csc_nnz] = kept;
    free(start); free(unique);
    *col_ptr_o = col_ptr; *row_ind_o = row_ind; *csc_val_o = csc_val;
    *perm_o = perm; *slot_ptr_o = slot_ptr; *csc_nnz_o = csc_nnz; *kept_o = kept;
    return 0;
fail:
    free(hist); free(start); free(unique); free(perm); free(col_ptr); free(row_ind); free(csc_val); free(slot_ptr);
    return PANGULU_STATUS_ALLOC_FAILED;
}

/* Uploads the CSC matrix and runs analysis and numerical factorization. */
static int factor_full(struct jorek_pangulu_state *s, int64_t n, int64_t nnz,
                       const int64_t *col_ptr, const int32_t *row_ind, const double *values)
{
    double t0 = now(), t1, t2, t3, t4;
    pangulu_status_t st;
    if (!cuda_ok(cudaMalloc((void **)&s->d_col_ptr, ((size_t)n + 1) * sizeof(int64_t)), "cudaMalloc(col_ptr)") ||
        !cuda_ok(cudaMalloc((void **)&s->d_row_ind, (size_t)nnz * sizeof(int32_t)), "cudaMalloc(row_ind)") ||
        !cuda_ok(cudaMalloc((void **)&s->d_values, (size_t)nnz * sizeof(double)), "cudaMalloc(values)") ||
        !cuda_ok(cudaMemcpy(s->d_col_ptr, col_ptr, ((size_t)n + 1) * sizeof(int64_t), cudaMemcpyHostToDevice), "cudaMemcpy(col_ptr)") ||
        !cuda_ok(cudaMemcpy(s->d_row_ind, row_ind, (size_t)nnz * sizeof(int32_t), cudaMemcpyHostToDevice), "cudaMemcpy(row_ind)") ||
        !cuda_ok(cudaMemcpy(s->d_values, values, (size_t)nnz * sizeof(double), cudaMemcpyHostToDevice), "cudaMemcpy(values)")) {
        free_matrix(s);
        return PANGULU_STATUS_ALLOC_FAILED;
    }
    t1 = now();
    st = pangulu_matrix_create(&s->matrix, PANGULU_MATRIX_LAYOUT_CSC, n, n, nnz, 1,
                               s->d_col_ptr, s->d_row_ind, s->d_values,
                               PANGULU_R_64I, PANGULU_R_32I, PANGULU_R_64F, PANGULU_LU, PANGULU_MEMORY_DEVICE);
    if (!pangulu_ok(st, "matrix_create")) { s->matrix = NULL; free_matrix(s); return (int)st; }
    t2 = now();
    st = pangulu_execute(s->handle, PANGULU_PHASE_ANALYSIS, s->matrix, NULL, NULL);
    if (!pangulu_ok(st, "analysis")) { free_matrix(s); return (int)st; }
    t3 = now();
    st = pangulu_execute(s->handle, PANGULU_PHASE_NUMERIC_FACTORISATION, s->matrix, NULL, NULL);
    if (!pangulu_ok(st, "numeric factorization")) { free_matrix(s); return (int)st; }
    t4 = now();
    fprintf(stderr, "PANGULU bridge: full factor n=%lld nnz=%lld upload=%.3f s create=%.3f s analysis=%.3f s "
            "numeric=%.3f s total=%.3f s\n", (long long)n, (long long)nnz,
            t1 - t0, t2 - t1, t3 - t2, t4 - t3, t4 - t0);
    s->n = n;
    s->csc_nnz = nnz;
    return 0;
}

/* Keeps the COO structure and the gather map. Without duplicates the CSC values are gathered on the
 * GPU with cusparseGather; with duplicates they are summed on the host in COO order. */
static int keep_cache(struct jorek_pangulu_state *s, int64_t nnz, const void *row, const void *col,
                      int32_t base, int bytes, int32_t *perm, int64_t *slot_ptr, int64_t kept)
{
    size_t ib = (size_t)nnz * (size_t)bytes;
    s->perm = perm; s->slot_ptr = slot_ptr;
    s->coo_row = malloc(ib > 0 ? ib : 1);
    s->coo_col = malloc(ib > 0 ? ib : 1);
    if (!s->coo_row || !s->coo_col) return PANGULU_STATUS_ALLOC_FAILED;
    copy_par(s->coo_row, row, ib);
    copy_par(s->coo_col, col, ib);
    s->coo_nnz = nnz; s->idx_bytes = bytes; s->indexing = base;
    if (!cuda_ok(cudaMalloc((void **)&s->d_coo_values, (size_t)(nnz > 0 ? nnz : 1) * sizeof(double)), "cudaMalloc(coo values)"))
        return PANGULU_STATUS_ALLOC_FAILED;
    s->gpu_gather = (kept == s->csc_nnz && s->sparse != NULL);
    if (s->gpu_gather) {
        if (!cuda_ok(cudaMalloc((void **)&s->d_perm, (size_t)(s->csc_nnz > 0 ? s->csc_nnz : 1) * sizeof(int32_t)), "cudaMalloc(perm)") ||
            !cuda_ok(cudaMemcpy(s->d_perm, perm, (size_t)s->csc_nnz * sizeof(int32_t), cudaMemcpyHostToDevice), "cudaMemcpy(perm)"))
            return PANGULU_STATUS_ALLOC_FAILED;
        free(s->perm); free(s->slot_ptr);
        s->perm = NULL; s->slot_ptr = NULL;
    } else {
        s->h_stage = malloc((size_t)(s->csc_nnz > 0 ? s->csc_nnz : 1) * sizeof(double));
        if (!s->h_stage) return PANGULU_STATUS_ALLOC_FAILED;
    }
    s->cache_valid = 1;
    return 0;
}

static int refactor_cached(struct jorek_pangulu_state *s, const double *values, double t_check)
{
    double t0 = now(), t1, t_upload, t_gather, t2;
    pangulu_status_t st;
    if (s->gpu_gather) {
        cusparseSpVecDescr_t x;
        cusparseDnVecDescr_t y;
        int ok;
        if (!cuda_ok(cudaMemcpy(s->d_coo_values, values, (size_t)s->coo_nnz * sizeof(double), cudaMemcpyHostToDevice), "cudaMemcpy(coo values)"))
            return PANGULU_STATUS_EXECUTION_FAILED;
        t1 = now(); t_upload = t1 - t0;
        ok = cusparseCreateSpVec(&x, s->coo_nnz, s->csc_nnz, s->d_perm, s->d_values, CUSPARSE_INDEX_32I,
                                 CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F) == CUSPARSE_STATUS_SUCCESS;
        ok = ok && cusparseCreateDnVec(&y, s->coo_nnz, s->d_coo_values, CUDA_R_64F) == CUSPARSE_STATUS_SUCCESS;
        ok = ok && cusparseGather(s->sparse, y, x) == CUSPARSE_STATUS_SUCCESS;
        if (!ok) { fprintf(stderr, "PANGULU bridge: cusparseGather failed\n"); return PANGULU_STATUS_EXECUTION_FAILED; }
        cusparseDestroySpVec(x); cusparseDestroyDnVec(y);
        cudaDeviceSynchronize();
        t_gather = now() - t1;
    } else {
        #pragma omp parallel for schedule(static)
        for (int64_t w = 0; w < s->csc_nnz; ++w) {
            double sum = values[s->perm[s->slot_ptr[w]]];
            for (int64_t k = s->slot_ptr[w] + 1; k < s->slot_ptr[w + 1]; ++k) sum += values[s->perm[k]];
            s->h_stage[w] = sum;
        }
        t1 = now(); t_gather = t1 - t0;
        if (!cuda_ok(cudaMemcpy(s->d_values, s->h_stage, (size_t)s->csc_nnz * sizeof(double), cudaMemcpyHostToDevice), "cudaMemcpy(csc values)"))
            return PANGULU_STATUS_EXECUTION_FAILED;
        t_upload = now() - t1;
    }
    t1 = now();
    st = pangulu_execute(s->handle, PANGULU_PHASE_REFACTORISATION, s->matrix, NULL, NULL);
    if (!pangulu_ok(st, "refactorisation")) return (int)st;
    t2 = now();
    fprintf(stderr, "PANGULU bridge: refactor n=%lld nnz=%lld check=%.3f s upload=%.3f s gather=%.3f s "
            "pangulu=%.3f s convert=%.3f s gpu_gather=%d\n", (long long)s->n, (long long)s->csc_nnz,
            t_check, t_upload, t_gather, t2 - t1, t_check + t_upload + t_gather, s->gpu_gather);
    return 0;
}

void *jorek_pangulu_create(int32_t gpu_index)
{
    struct jorek_pangulu_state *s = calloc(1, sizeof(*s));
    if (s == NULL) return NULL;
    s->gpu_index = gpu_index;
    if (create_handle(s) != 0) { free(s); return NULL; }
    if (cusparseCreate(&s->sparse) != CUSPARSE_STATUS_SUCCESS) {
        fprintf(stderr, "PANGULU bridge: cusparseCreate failed; refactorization gathers on the host\n");
        s->sparse = NULL;
    }
    return s;
}

int jorek_pangulu_factor_coo(void *handle, int64_t n, int64_t nnz, const void *row, const void *col,
                             const double *values, int32_t indexing, int32_t idx_bytes)
{
    struct jorek_pangulu_state *s = handle;
    double t0 = now(), t_check, t_built, t_factored, t_cached;
    int64_t *col_ptr = NULL, *slot_ptr = NULL, csc_nnz = 0, kept = 0;
    int32_t *row_ind = NULL, *perm = NULL;
    double *csc_val = NULL;
    int status;

    if (s == NULL || s->handle == NULL) return PANGULU_STATUS_NOT_INITIALIZED;
    if (n <= 0 || nnz < 0 || nnz >= INT32_MAX || row == NULL || col == NULL || values == NULL ||
        (idx_bytes != 4 && idx_bytes != 8)) return PANGULU_STATUS_EXECUTION_FAILED;

    /* Same structure as the last full factorization: new values only, then refactorization. */
    if (s->reuse_l2 && s->cache_valid && s->matrix != NULL && s->n == n && s->coo_nnz == nnz &&
        s->idx_bytes == idx_bytes && s->indexing == indexing &&
        equal_par(s->coo_row, row, (size_t)nnz * idx_bytes) && equal_par(s->coo_col, col, (size_t)nnz * idx_bytes)) {
        status = refactor_cached(s, values, now() - t0);
        if (status == 0) {
            fprintf(stderr, "PANGULU bridge: call total=%.3f s mode=refactor\n", now() - t0);
            return 0;
        }
        fprintf(stderr, "PANGULU bridge: cached refactorisation failed (%d); full factor\n", status);
    }
    t_check = now() - t0;

    free_cache(s);
    if (s->matrix != NULL) {
        free_matrix(s);
        pangulu_destroy(s->handle);
        s->handle = NULL;
        if ((status = create_handle(s)) != 0) return status;
    }
    status = build_csc(n, nnz, row, col, values, indexing, idx_bytes,
                       &col_ptr, &row_ind, &csc_val, &perm, &slot_ptr, &csc_nnz, &kept);
    if (status != 0) return status;
    t_built = now();
    status = factor_full(s, n, csc_nnz, col_ptr, row_ind, csc_val);
    t_factored = now();
    free(col_ptr); free(row_ind); free(csc_val);
    if (status != 0) { free(perm); free(slot_ptr); return status; }
    if (keep_cache(s, nnz, row, col, indexing, idx_bytes, perm, slot_ptr, kept) != 0) {
        free_cache(s);
        fprintf(stderr, "PANGULU bridge: cache setup failed; continuing without cache\n");
    }
    t_cached = now();
    fprintf(stderr, "PANGULU bridge: COO to CSC n=%lld input_nnz=%lld csc_nnz=%lld check=%.3f s convert=%.3f s "
            "cache=%.3f s dups=%d mode=full\n", (long long)n, (long long)nnz, (long long)csc_nnz,
            t_check, t_built - t0 - t_check, t_cached - t_factored, (int)(csc_nnz != kept));
    fprintf(stderr, "PANGULU bridge: call total=%.3f s mode=full\n", now() - t0);
    return 0;
}

int jorek_pangulu_solve(void *handle, int64_t n, int32_t nrhs, const double *b, double *x)
{
    struct jorek_pangulu_state *s = handle;
    pangulu_vector_t vb = NULL, vx = NULL;
    double *d_b = NULL, *d_x = NULL;
    size_t bytes;
    int status = 0;

    if (s == NULL || s->handle == NULL || s->matrix == NULL || s->n != n) return PANGULU_STATUS_NOT_INITIALIZED;
    if (nrhs < 1 || b == NULL || x == NULL) return PANGULU_STATUS_EXECUTION_FAILED;
    bytes = (size_t)n * (size_t)nrhs * sizeof(double);
    if (!cuda_ok(cudaMalloc((void **)&d_b, bytes), "cudaMalloc(b)") ||
        !cuda_ok(cudaMalloc((void **)&d_x, bytes), "cudaMalloc(x)") ||
        !cuda_ok(cudaMemcpy(d_b, b, bytes, cudaMemcpyHostToDevice), "cudaMemcpy(b)")) {
        status = PANGULU_STATUS_ALLOC_FAILED;
    } else if (!pangulu_ok(pangulu_multiple_vector_create(&vb, n, nrhs, n, d_b, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "vector_create(b)") ||
               !pangulu_ok(pangulu_multiple_vector_create(&vx, n, nrhs, n, d_x, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "vector_create(x)") ||
               !pangulu_ok(pangulu_execute(s->handle, PANGULU_PHASE_SOLVE, s->matrix, vx, vb), "solve")) {
        status = PANGULU_STATUS_EXECUTION_FAILED;
    } else if (!cuda_ok(cudaMemcpy(x, d_x, bytes, cudaMemcpyDeviceToHost), "cudaMemcpy(x)")) {
        status = PANGULU_STATUS_EXECUTION_FAILED;
    }
    if (vx != NULL) pangulu_vector_destroy(vx);
    if (vb != NULL) pangulu_vector_destroy(vb);
    cudaFree(d_x);
    cudaFree(d_b);
    return status;
}

void jorek_pangulu_destroy(void *handle)
{
    struct jorek_pangulu_state *s = handle;
    if (s == NULL) return;
    free_matrix(s);
    free_cache(s);
    if (s->sparse != NULL) cusparseDestroy(s->sparse);
    if (s->handle != NULL) pangulu_destroy(s->handle);
    free(s);
}
