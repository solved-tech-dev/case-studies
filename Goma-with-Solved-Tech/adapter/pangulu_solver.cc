// First real-valued Newton system, one right-hand side, zero-based indices.
#include <fstream>
#include <limits>
#include <iomanip>
#include <numeric>
#include <omp.h>
#include <chrono>
#include <cuda_runtime_api.h>
#include <pangulu.h>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

struct Matrix {
  std::vector<int64_t> offsets;
  std::vector<int32_t> rows;
  std::vector<double> values;
};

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

static std::vector<double> solve_csc(Matrix &matrix, const std::vector<double> &rhs, bool matching)
{
  const auto n = static_cast<int>(rhs.size());
  auto &offsets = matrix.offsets;
  auto &rows = matrix.rows;
  auto &values = matrix.values;
  std::cout << "PanguLU n=" << n << " nnz=" << offsets.back() << std::endl;
  std::vector<double> solution(n);
  Resources gpu;
  check(pangulu_create(0, &gpu.handle), "create");
  check(pangulu_config_set(gpu.handle, PANGULU_REORDERING_METHOD, matching ? L1 : L0), "configure matching");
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
  auto phase = [&](const char *label, auto kind, bool solve = false) {
    auto synchronize = [] {
      const auto status = cudaDeviceSynchronize();
      if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
    };
    synchronize();
    const auto begin = std::chrono::steady_clock::now();
    check(pangulu_execute(gpu.handle, kind, gpu.matrix,
                          solve ? gpu.solution : nullptr, solve ? gpu.rhs : nullptr), label);
    synchronize();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    std::cout << label << "_s=" << seconds << '\n';
    return seconds;
  };
  const double analysis = phase("analysis", PANGULU_PHASE_ANALYSIS);
  const double numeric = phase("numeric", PANGULU_PHASE_NUMERIC_FACTORISATION);
  const double backsolve = phase("backsolve", PANGULU_PHASE_SOLVE, true);
  std::cout << "total_solver_s=" << analysis + numeric + backsolve << '\n';
  check(pangulu_device_copy(gpu.handle, solution.data(), gpu.device_solution, bytes,
                            PANGULU_COPY_DEVICE_TO_HOST), "download solution");
  return solution;
}

template<class T> static std::vector<T> read_array(std::ifstream &input, size_t count)
{
  std::vector<T> result(count);
  if (!input.read(reinterpret_cast<char *>(result.data()), sizeof(T)*count))
    throw std::runtime_error("Truncated system");
  return result;
}

int main(int argc, char **argv) try {
  if (argc != 4) throw std::runtime_error("Usage: pangulu_solver system.bin ND-L0|ND-L1 solution.f64");
  const std::string policy=argv[2];
  if (policy!="ND-L0" && policy!="ND-L1") throw std::runtime_error("Unknown ordering");
  std::ifstream file(argv[1],std::ios::binary|std::ios::ate);
  const auto bytes=file.tellg();
  file.seekg(0);
  auto header=read_array<int64_t>(file,3);
  const int64_t n=header[0], nz=header[1];
  if (n<=0 || n>=INT32_MAX || nz<n || nz>INT32_MAX || header[2]!=8 ||
      bytes!=std::streamoff(24+8*(n+1)+12*nz+8*n))
    throw std::runtime_error("Invalid dimensions, file length or scalar type");
  auto ptr=read_array<int64_t>(file,n+1);
  auto col=read_array<int32_t>(file,nz);
  auto a=read_array<double>(file,nz);
  auto b=read_array<double>(file,n);
  if (ptr.front()!=0 || ptr.back()!=nz || !std::is_sorted(ptr.begin(),ptr.end()))
    throw std::runtime_error("Bad row pointers");
  Matrix csc;
  csc.offsets.assign(n+1,0);
  for (int i=0;i<n;++i) {
    int prev=-1;
    if (!std::isfinite(b[i])) throw std::runtime_error("Nonfinite RHS");
    for (auto k=ptr[i];k<ptr[i+1];++k) {
      if (col[k]<=prev || col[k]>=n || !std::isfinite(a[k]))
        throw std::runtime_error("Expected finite, sorted CSR with unique column indices");
      prev=col[k];
      ++csc.offsets[col[k]+1];
    }
  }
  std::partial_sum(csc.offsets.begin(),csc.offsets.end(),csc.offsets.begin());
  auto next=csc.offsets;
  csc.rows.resize(nz); csc.values.resize(nz);
  for (int i=0;i<n;++i)
    for (auto k=ptr[i];k<ptr[i+1];++k) {
      const auto pos=next[col[k]]++;
      csc.rows[pos]=i; csc.values[pos]=a[k];
    }
  cudaDeviceProp dev{};
  if (cudaSetDevice(0)!=cudaSuccess || cudaGetDeviceProperties(&dev,0)!=cudaSuccess)
    throw std::runtime_error("No usable CUDA device 0");
  std::cout<<std::setprecision(12)<<"PanguLU "<<PANGULU_VERSION_STRING
           <<" policy="<<policy<<" threads="<<omp_get_max_threads()<<" device="<<dev.name<<'\n';
  const auto x=solve_csc(csc,b,policy=="ND-L1");
  double r2=0,b2=0;
  #pragma omp parallel for reduction(+:r2,b2)
  for (int i=0;i<n;++i) {
    double r=-b[i];
    for (auto j=ptr[i];j<ptr[i+1];++j) r+=a[j]*x[col[j]];
    r2+=r*r; b2+=b[i]*b[i];
  }
  double rel=std::sqrt(r2/b2);
  std::cout<<"relative_residual="<<rel<<'\n';
  if (!(b2>0 && std::isfinite(b2) && rel<=1e-8))
    throw std::runtime_error("Residual check failed");
  std::ofstream output(argv[3],std::ios::binary);
  output.exceptions(std::ios::failbit|std::ios::badbit);
  output.write(reinterpret_cast<const char*>(x.data()),n*sizeof(double));
  output.close();
  std::cout<<"VALIDATED\n";
} catch(const std::exception &e) {
  std::cerr<<"PanguLU: "<<e.what()<<'\n';
  return 1;
}
