// SPDX-License-Identifier: LGPL-2.1-or-later
#include "pangulu_solver.h"
#include <pangulu.h>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  void check(pangulu_status_t status, const char *operation)
  {
    if (status != 0)
      throw std::runtime_error(std::string(operation) + " failed (PanguLU status " +
                               std::to_string(status) + ")");
  }

  struct Resources
  {
    pangulu_handle_t handle{};
    pangulu_matrix_t matrix{};
    pangulu_vector_t rhs{}, solution{};
    void *device_rhs = nullptr, *device_solution = nullptr;

    Resources() = default;
    Resources(const Resources &) = delete;
    Resources &operator=(const Resources &) = delete;
    ~Resources()
    {
      if (solution) pangulu_vector_destroy(solution);
      if (rhs) pangulu_vector_destroy(rhs);
      if (matrix) pangulu_matrix_destroy(matrix);
      if (device_solution) pangulu_device_free(handle, device_solution);
      if (device_rhs) pangulu_device_free(handle, device_rhs);
      if (handle) pangulu_destroy(handle);
    }
  };
}

void solved_tech::solve(const dealii::SparseMatrix<double> &matrix,
                        const dealii::Vector<double> &rhs,
                        dealii::Vector<double> &solution)
{
  const std::int64_t n = matrix.m();
  if (n <= 0 || n > std::numeric_limits<std::int32_t>::max() ||
      matrix.m() != matrix.n() || rhs.size() != matrix.m() || &rhs == &solution)
    throw std::invalid_argument("Expected a square matrix, matching RHS and separate solution");

  // Retain all stored entries, including explicit zeros. Scattering rows in
  // increasing order gives sorted row indices within each CSC column.
  std::vector<std::int64_t> offsets(n + 1, 0);
  for (auto it = matrix.begin(); it != matrix.end(); ++it)
    ++offsets[it->column() + 1];
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  auto next = offsets;
  std::vector<std::int32_t> rows(offsets.back());
  std::vector<double> values(offsets.back());
  for (auto it = matrix.begin(); it != matrix.end(); ++it)
  {
    const auto pos = next[it->column()]++;
    rows[pos] = it->row();
    values[pos] = it->value();
  }

  Resources gpu;
  check(pangulu_create(0, &gpu.handle), "create");
  check(pangulu_config_set(gpu.handle, PANGULU_REORDERING_METHOD, L0), "configure L0");
  check(pangulu_reordering_algo_set(gpu.handle, PANGULU_REORDERING_ALGO_ND), "configure ND");
  check(pangulu_matrix_create(&gpu.matrix, PANGULU_MATRIX_LAYOUT_CSC, n, n,
                              offsets.back(), 1, offsets.data(), rows.data(), values.data(),
                              PANGULU_R_64I, PANGULU_R_32I, PANGULU_R_64F,
                              PANGULU_LU, PANGULU_MEMORY_HOST), "create matrix");
  const auto bytes = static_cast<std::size_t>(n) * sizeof(double);
  check(pangulu_device_alloc(gpu.handle, &gpu.device_rhs, bytes), "allocate RHS");
  check(pangulu_device_alloc(gpu.handle, &gpu.device_solution, bytes), "allocate solution");
  check(pangulu_device_copy(gpu.handle, gpu.device_rhs, rhs.begin(), bytes,
                            PANGULU_COPY_HOST_TO_DEVICE), "upload RHS");
  check(pangulu_multiple_vector_create(&gpu.rhs, n, 1, n, gpu.device_rhs,
                                       PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create RHS");
  check(pangulu_multiple_vector_create(&gpu.solution, n, 1, n, gpu.device_solution,
                                       PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create solution");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_ANALYSIS, gpu.matrix, nullptr, nullptr), "analysis");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_NUMERIC_FACTORISATION, gpu.matrix,
                        nullptr, nullptr), "factorization");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_SOLVE, gpu.matrix, gpu.solution, gpu.rhs), "solve");

  solution.reinit(rhs.size());
  check(pangulu_device_copy(gpu.handle, solution.begin(), gpu.device_solution, bytes,
                            PANGULU_COPY_DEVICE_TO_HOST), "download solution");
  dealii::Vector<double> residual(rhs.size());
  matrix.vmult(residual, solution);
  residual -= rhs;
  const double norm_b = rhs.l2_norm();
  const double error = norm_b > 0 ? residual.l2_norm() / norm_b : residual.l2_norm();
  std::cout << "PanguLU " << PANGULU_VERSION_STRING << " n=" << n << " nnz=" << offsets.back()
            << (norm_b > 0 ? " relative_residual=" : " absolute_residual=") << error << std::endl;
  if (!std::isfinite(error) || error > 1e-8)
    throw std::runtime_error("Original-system residual exceeds 1e-8");
}
