// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 解得科技
// C interface between JOREK's Fortran solver module and the PanguLU adapter.
#ifndef JOREK_PANGULU_BRIDGE_H
#define JOREK_PANGULU_BRIDGE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Creates a PanguLU handle on the given GPU. Returns NULL on failure. */
void *jorek_pangulu_create(int32_t gpu_index);

/* Factorizes an n x n COO matrix (row and col hold int32 or int64 indices, idx_bytes = 4 or 8,
 * indexing = 0 or 1; duplicates are summed). When the structure equals that of the previous call,
 * only the values are uploaded and the matrix is refactorized. Returns 0 on success. */
int jorek_pangulu_factor_coo(void *handle, int64_t n, int64_t nnz, const void *row, const void *col,
                             const double *values, int32_t indexing, int32_t idx_bytes);

/* Solves for nrhs right-hand sides stored column by column in b. Returns 0 on success. */
int jorek_pangulu_solve(void *handle, int64_t n, int32_t nrhs, const double *b, double *x);

void jorek_pangulu_destroy(void *handle);

#ifdef __cplusplus
}
#endif

#endif
