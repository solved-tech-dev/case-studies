// SPDX-License-Identifier: LGPL-2.1-or-later
#include <fstream>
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

// Input is a native-endian CSC stream produced by matrix_bridge.c on the same host.
template <class T>
std::vector<T> read_array(std::istream &input, std::size_t count)
{
  std::vector<T> data(count);
  input.read(reinterpret_cast<char *>(data.data()), count * sizeof(T));
  return data;
}

int main(int argc, char **argv)
try
{
  if (argc != 3) throw std::runtime_error("Expected input and solution file paths");
  std::ifstream input(argv[1], std::ios::binary);
  input.exceptions(std::ios::failbit | std::ios::badbit);
  const auto header = read_array<std::int64_t>(input, 2);
  const auto n = header[0], nnz = header[1];
  if (n < 1 || n > INT32_MAX || nnz < 1) throw std::runtime_error("Invalid matrix dimensions");
  auto offsets = read_array<std::int64_t>(input, n + 1);
  if (offsets.front() != 0 || offsets.back() != nnz) throw std::runtime_error("Invalid CSC offsets");
  auto rows = read_array<std::int32_t>(input, nnz);
  auto values = read_array<double>(input, nnz);
  auto rhs = read_array<double>(input, n);
  std::vector<double> solution(n);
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
  check(pangulu_device_copy(gpu.handle, gpu.device_rhs, rhs.data(), bytes,
                            PANGULU_COPY_HOST_TO_DEVICE), "upload RHS");
  check(pangulu_multiple_vector_create(&gpu.rhs, n, 1, n, gpu.device_rhs,
                                       PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create RHS");
  check(pangulu_multiple_vector_create(&gpu.solution, n, 1, n, gpu.device_solution,
                                       PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create solution");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_ANALYSIS, gpu.matrix, nullptr, nullptr), "analysis");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_NUMERIC_FACTORISATION, gpu.matrix,
                        nullptr, nullptr), "factorization");
  check(pangulu_execute(gpu.handle, PANGULU_PHASE_SOLVE, gpu.matrix, gpu.solution, gpu.rhs), "solve");

  check(pangulu_device_copy(gpu.handle, solution.data(), gpu.device_solution, bytes,
                            PANGULU_COPY_DEVICE_TO_HOST), "download solution");
  std::ofstream output(argv[2], std::ios::binary);
  output.exceptions(std::ios::failbit | std::ios::badbit);
  output.write(reinterpret_cast<const char *>(solution.data()), bytes);
  output.close();
  return 0;
}
catch (const std::exception &error)
{
  std::cerr << "PanguLU worker: " << error.what() << std::endl;
  return 1;
}
