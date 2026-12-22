/* Goma's SL_UMF has already merged the MSR diagonal into the CSR rows.
 * Only the first Newton system of a serial process is exported. */
#pragma once
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static void export_first_csr(int n, int nz, const int *ptr, const int *col,
                             const double *a, const double *b) {
  const int64_t header[] = {n, nz, 8};
  const uint16_t endian = 1;
  if (*(const unsigned char *)&endian != 1 || sizeof(int) != 4 ||
      sizeof(double) != 8 || n <= 0 || nz < n || ptr[0] || ptr[n] != nz || !b)
    exit(EXIT_FAILURE);
  FILE *f = fopen("system.partial", "wbx");
  if (!f) { perror("open system.partial"); exit(EXIT_FAILURE); }
  if (fwrite(header, sizeof(int64_t), 3, f) != 3) exit(EXIT_FAILURE);
  for (int i = 0; i <= n; ++i) {
    const int64_t offset = ptr[i];
    if (fwrite(&offset, sizeof offset, 1, f) != 1) exit(EXIT_FAILURE);
  }
  if (fwrite(col, sizeof(int), nz, f) != (size_t)nz ||
      fwrite(a, sizeof(double), nz, f) != (size_t)nz ||
      fwrite(b, sizeof(double), n, f) != (size_t)n ||
      fclose(f) || rename("system.partial", "system.bin")) {
    perror("write CSR"); exit(EXIT_FAILURE);
  }
  fprintf(stderr, "GOMA_EXPORTED n=%d nnz=%d\n", n, nz);
  fflush(NULL);
  /* Stop before Goma calls its native factorization. Single process only. */
  _Exit(EXIT_SUCCESS);
}
