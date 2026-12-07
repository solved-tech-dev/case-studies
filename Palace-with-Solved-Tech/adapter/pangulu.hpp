// SPDX-License-Identifier: Apache-2.0
#ifndef PALACE_LINALG_PANGULU_HPP
#define PALACE_LINALG_PANGULU_HPP

#include <algorithm>
#include <complex>
#include <cstdint>
#include <numeric>
#include <vector>
#include <cuda_runtime_api.h>
#include <pangulu.h>
#include "linalg/complexcsr.hpp"
#include "linalg/iterative.hpp"
#include "utils/communication.hpp"

namespace palace
{

// Direct solver for single-rank assembled operators. Each new operator is factored once.
// Multiple excitations on the same operator reuse the factors and GPU vector storage.
template <OperatorType OperType>
class PanguLUSolver final : public IterativeSolver<OperType>
{
  using Base = IterativeSolver<OperType>;
  using VecType = typename Base::VecType;
  using Scalar = typename Base::ScalarType;
  static constexpr bool is_complex = std::is_same_v<Scalar, std::complex<double>>;
  static_assert(PANGULU_ABI_VERSION == 2);
  struct Factors
  {
    std::vector<int64_t> columns;
    std::vector<int32_t> rows;
    std::vector<Scalar> values;
    pangulu_handle_t handle = nullptr;
    pangulu_matrix_t matrix = nullptr;
    pangulu_vector_t b = nullptr, x = nullptr;
    void *rhs = nullptr, *solution = nullptr;
    ~Factors()
    {
      if (x) { pangulu_vector_destroy(x); }
      if (b) { pangulu_vector_destroy(b); }
      if (matrix) { pangulu_matrix_destroy(matrix); }
      if (handle) { pangulu_destroy(handle); }
      if (rhs) { cudaFree(rhs); }
      if (solution) { cudaFree(solution); }
    }
  };
  std::unique_ptr<Factors> factors;
  static void Check(pangulu_status_t status, const char *what)
  {
    MFEM_VERIFY(status == 0, "PanguLU " << what << " returned " << int(status));
  }
  static void Check(cudaError_t status, const char *what)
  {
    MFEM_VERIFY(status == cudaSuccess, what << ": " << cudaGetErrorString(status));
  }

public:
  PanguLUSolver(MPI_Comm comm, int print) : Base(comm, print)
  {
    MFEM_VERIFY(Mpi::Size(comm) == 1, "PanguLU currently requires one MPI rank");
  }

  void SetOperator(const OperType &op) override
  {
    Base::SetOperator(op);
    factors.reset();
    const auto *mg = dynamic_cast<const BaseMultigridOperator<OperType> *>(&op);
    const auto &assembled = mg ? mg->GetFinestOperator() : op;
    ComplexLocalCSR csr = [&]()
    {
      if constexpr (is_complex)
      {
        ComplexLocalCSR matrix(assembled);
        ReleaseParallelAssemble(assembled);
        return matrix;
      }
      else
      {
        ComplexWrapperOperator wrapper(&assembled, nullptr);
        ComplexLocalCSR matrix(wrapper);
        ReleaseParallelAssemble(wrapper);
        return matrix;
      }
    }();
    const int n = csr.n_loc;
    MFEM_VERIFY(n > 0 && csr.first_row == 0 && csr.n_glob == n, "Expected a full local matrix");
    factors = std::make_unique<Factors>();
    auto &f = *factors;
    f.columns.assign(size_t(n) + 1, 0);
    for (auto col : csr.J) { ++f.columns.at(size_t(col) + 1); }
    std::partial_sum(f.columns.begin(), f.columns.end(), f.columns.begin());
    auto next = f.columns;
    f.rows.resize(csr.J.size());
    f.values.resize(csr.J.size());
    for (int i = 0; i < n; ++i)
    {
      for (auto k = csr.I[i]; k < csr.I[i + 1]; ++k)
      {
        auto pos = next[csr.J[k]]++;
        f.rows[pos] = i;
        if constexpr (is_complex) { f.values[pos] = csr.V[k]; }
        else { f.values[pos] = csr.V[k].real(); }
      }
    }
    constexpr auto dtype = is_complex ? PANGULU_C_64F : PANGULU_R_64F;
    Check(pangulu_create(0, &f.handle), "create");
    Check(pangulu_config_set(f.handle, PANGULU_REORDERING_METHOD, L0), "ordering");
    Check(pangulu_matrix_create(&f.matrix, PANGULU_MATRIX_LAYOUT_CSC, n, n, f.rows.size(), 1,
                                f.columns.data(), f.rows.data(), f.values.data(), PANGULU_R_64I,
                                PANGULU_R_32I, dtype, PANGULU_LU, PANGULU_MEMORY_HOST), "matrix");
    Check(cudaMalloc(&f.rhs, n * sizeof(Scalar)), "allocate RHS");
    Check(cudaMalloc(&f.solution, n * sizeof(Scalar)), "allocate solution");
    Check(pangulu_multiple_vector_create(&f.b, n, 1, n, f.rhs, dtype, PANGULU_MEMORY_DEVICE), "RHS");
    Check(pangulu_multiple_vector_create(&f.x, n, 1, n, f.solution, dtype, PANGULU_MEMORY_DEVICE), "solution");
    Check(pangulu_execute(f.handle, PANGULU_PHASE_ANALYSIS, f.matrix, nullptr, nullptr), "analysis");
    Check(cudaDeviceSynchronize(), "complete analysis");
    Check(pangulu_execute(f.handle, PANGULU_PHASE_NUMERIC_FACTORISATION, f.matrix, nullptr, nullptr), "factorization");
    Check(cudaDeviceSynchronize(), "complete factorization");
    Mpi::Print(this->comm, " PanguLU LU: {} unknowns, {} entries, {}\n", n, f.rows.size(),
               is_complex ? "complex FP64" : "real FP64");
  }

  void Mult(const VecType &b, VecType &x) const override
  {
    MFEM_VERIFY(factors && b.Size() == this->height && x.Size() == b.Size(), "Unexpected PanguLU vector size");
    auto &f = *factors;
    const int n = b.Size();
    const size_t bytes = size_t(n) * sizeof(Scalar);
    std::vector<Scalar> packed;
    const void *rhs;
    void *solution;
    if constexpr (is_complex)
    {
      packed.resize(n);
      const auto *br = b.Real().HostRead(), *bi = b.Imag().HostRead();
      for (int i = 0; i < n; ++i) { packed[i] = {br[i], bi[i]}; }
      rhs = solution = packed.data();
    }
    else
    {
      rhs = b.HostRead();
      solution = x.HostWrite();
    }
    Check(cudaMemcpy(f.rhs, rhs, bytes, cudaMemcpyHostToDevice), "upload RHS");
    Check(cudaMemset(f.solution, 0, bytes), "initialize solution");
    Check(pangulu_execute(f.handle, PANGULU_PHASE_SOLVE, f.matrix, f.x, f.b), "solve");
    Check(cudaMemcpy(solution, f.solution, bytes, cudaMemcpyDeviceToHost), "download solution");
    if constexpr (is_complex)
    {
      auto *xr = x.Real().HostWrite(), *xi = x.Imag().HostWrite();
      for (int i = 0; i < n; ++i) { xr[i] = packed[i].real(); xi[i] = packed[i].imag(); }
    }
    VecType residual(n);
    this->A->Mult(x, residual);
    residual -= b;
    this->initial_res = linalg::Norml2(this->comm, b);
    this->final_res = linalg::Norml2(this->comm, residual);
    this->converged = std::isfinite(this->final_res) &&
        this->final_res <= std::max(this->abs_tol, this->rel_tol * this->initial_res);
    this->final_it = 1;
    Mpi::Print(this->comm, " PanguLU original-system residual: ||Ax-b||={:.12e}, ||b||={:.12e}\n",
               this->final_res, this->initial_res);
  }
};

}  // namespace palace
#endif
