// SPDX-License-Identifier: GPL-3.0-or-later
#define _GNU_SOURCE
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <spawn.h>
#include <sys/wait.h>

extern char **environ;

/* Each run-case invocation supplies a private scratch directory. The binary
 * files keep the solver's CUDA/OpenMP libraries out of the Code_Aster process. */
int run_pangulu(int64_t n, int64_t nnz, const int64_t *offsets,
                const int32_t *rows, const double *values,
                const double *rhs, double *solution)
{
    const char *dir = getenv("CA_CASE_TMP"), *launcher = getenv("CA_WORKER_LAUNCHER");
    char *matrix = NULL, *answer = NULL;
    int rc = 1, status;
    pid_t worker, finished;
    if (!dir || !launcher || asprintf(&matrix, "%s/matrix", dir) < 0 ||
        asprintf(&answer, "%s/answer", dir) < 0) goto done;
    FILE *stream = fopen(matrix, "wb");
    if (!stream) goto done;
    const int64_t header[] = {n, nnz};
    int ok = fwrite(header, sizeof(*header), 2, stream) == 2 &&
             fwrite(offsets, sizeof(*offsets), n + 1, stream) == (size_t)n + 1 &&
             fwrite(rows, sizeof(*rows), nnz, stream) == (size_t)nnz &&
             fwrite(values, sizeof(*values), nnz, stream) == (size_t)nnz &&
             fwrite(rhs, sizeof(*rhs), n, stream) == (size_t)n;
    if (fclose(stream) || !ok) goto done;
    char *args[] = {(char *)launcher, matrix, answer, NULL};
    if (posix_spawn(&worker, launcher, NULL, NULL, args, environ)) goto done;
    do { finished = waitpid(worker, &status, 0); } while (finished < 0 && errno == EINTR);
    if (finished < 0 || !WIFEXITED(status) || WEXITSTATUS(status)) goto done;
    stream = fopen(answer, "rb");
    if (!stream) goto done;
    ok = fread(solution, sizeof(*solution), n, stream) == (size_t)n && fgetc(stream) == EOF;
    if (!fclose(stream) && ok) rc = 0;
done:
    if (matrix) { unlink(matrix); free(matrix); }
    if (answer) { unlink(answer); free(answer); }
    if (rc) fprintf(stderr, "Could not complete PanguLU worker exchange\n");
    return rc;
}
