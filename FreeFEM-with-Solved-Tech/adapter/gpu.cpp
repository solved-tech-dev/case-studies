// FreeFEM global CSR to XianzhiKrylov. Based on the shared FEniCSx C API bridge.
#include <chrono>
#include <stdexcept>
#include <cstdio>
#include <string>
#include "result.hpp"
static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
#include <cuda_runtime_api.h>
#include <XianzhiKrylovAPI.h>

static void ck(int s, const char *call) {
  if (s)
    throw std::runtime_error(std::string(call) + " status=" + std::to_string(s));
}
#define CHECK(f) ck((f), #f)
struct Resources {
  xianzhikrylov_handle_t h{};
  xianzhikrylov_matrix_t A{};
  xianzhikrylov_vector_t x{}, b{};
  void *p{};
  ~Resources() {
    if (h)
      xianzhikrylov_destroy(h);
    if (A)
      xianzhikrylov_matrix_destroy(A);
    if (x)
      xianzhikrylov_vector_destroy(x);
    if (b)
      xianzhikrylov_vector_destroy(b);
    if (p)
      cudaFree(p);
  }
};
extern "C" int gpu_solve(int n, int nz, int *ia, int *ja, double *a, double *b, double *x, Row *out,
                         const char *config) try {

  Resources r;
  CHECK(xianzhikrylov_create(0, &r.h));
  // Jacobi is built inside XianzhiKrylov.
  CHECK(xianzhikrylov_config_set(r.h, XIANZHIKRYLOV_CONFIG_JSON, config));
  // Both descriptors and the solver use these device buffers.
  CHECK(cudaMalloc(&r.p, 8ull * (nz + 2 * n) + 4ull * (n + 1 + nz)));
  double *da = (double *)r.p, *db = da + nz, *dx = db + n;
  int *di = (int *)(dx + n), *dj = di + n + 1;
  CHECK(cudaMemcpy(da, a, 8ull * nz, cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(db, b, 8ull * n, cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(dx, x, 8ull * n, cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(di, ia, 4ull * (n + 1), cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(dj, ja, 4ull * nz, cudaMemcpyHostToDevice));
  CHECK(cudaDeviceSynchronize());
  xianzhikrylov_matrix_data_t d{};
  d.abi_version = XIANZHIKRYLOV_ABI_VERSION;
  d.struct_size = sizeof d;
  d.format = XIANZHIKRYLOV_CSR;
  d.value_type = XIANZHIKRYLOV_FP64;
  d.index_type = XIANZHIKRYLOV_INDEX_I32;
  d.block_size = 1;
  d.block_layout = XIANZHIKRYLOV_BLOCK_ROW_MAJOR;
  d.memory_space = XIANZHIKRYLOV_DEVICE;
  d.rows = d.columns = n;
  d.entries = nz;
  d.row_offsets = {di, 4ull * (n + 1)};
  d.column_indices = {dj, 4ull * nz};
  d.values = {da, 8ull * nz};

  CHECK(xianzhikrylov_matrix_create(&r.A, &d));
  CHECK(xianzhikrylov_vector_create(&r.x, n, dx, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE));
  CHECK(xianzhikrylov_vector_create(&r.b, n, db, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE));
  CHECK(cudaDeviceSynchronize());

  // Synchronize each phase before reading the host clock.
  auto t = now();
  CHECK(xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_ANALYSIS, r.A, nullptr, nullptr));
  CHECK(cudaDeviceSynchronize());
  out->analysis = now() - t;
  t = now();
  CHECK(xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_NUMERIC_PREPARE, r.A, nullptr, nullptr));
  CHECK(cudaDeviceSynchronize());
  out->setup = now() - t;

  // SOLVE includes all Jacobi applications.
  t = now();
  int status = xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_SOLVE, r.A, r.x, r.b);
  CHECK(cudaDeviceSynchronize());
  out->solve = now() - t;

  // The caller checks the returned solution against the distributed system.
  xianzhikrylov_solve_info_t info{};
  info.abi_version = XIANZHIKRYLOV_SOLVE_INFO_ABI_VERSION;
  info.struct_size = sizeof(info);
  CHECK(xianzhikrylov_get_solve_info(r.h, &info));
  out->it = info.iterations;
  out->route = info.final_route_id;
  out->fallback = info.fallback_count;
  CHECK(cudaMemcpy(x, dx, 8ull * n, cudaMemcpyDeviceToHost));
  CHECK(cudaDeviceSynchronize());
  if (info.effective_precision || info.fallback_count)
    throw std::runtime_error("unexpected GPU precision/route fallback");
  out->converged = info.converged;
  if (status != XIANZHIKRYLOV_CONVERGED || !info.converged) {
    fprintf(stderr, "SOLVE status=%d converged=%d iterations=%d\n", status, info.converged,
            info.iterations);
    return -2;
  }
  return 0;
} catch (const std::exception &e) {
  fprintf(stderr, "XianzhiKrylov bridge: %s\n", e.what());
  return -1;
}
