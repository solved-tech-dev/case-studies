#include "simulation.h"
#include <cuda_runtime_api.h>
#include <pangulu.h>
#include <omp.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
void check(int status, const char* operation) {
    if (status != 0)
        throw std::runtime_error(std::string(operation) + " returned " + std::to_string(status));
}

class Buffer {
  public:
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() {
        if (data)
            cudaFree(data);
    }

    void allocate(size_t bytes) { check(cudaMalloc(&data, bytes), "cudaMalloc"); }
    template <typename T>
    void upload(const T* src, size_t count) {
        check(cudaMemcpy(data, src, count * sizeof(T), cudaMemcpyHostToDevice), "upload");
    }
    void* data = nullptr;
};

class PanguLUSolver final : public chrono::ChDirectSolverLS {
  public:
    explicit PanguLUSolver(bool use_matching) : matching(use_matching) { LockSparsityPattern(true); }
    ~PanguLUSolver() override {
        if (x)
            pangulu_vector_destroy(x);
        if (b)
            pangulu_vector_destroy(b);
        if (matrix)
            pangulu_matrix_destroy(matrix);
        if (handle)
            pangulu_destroy(handle);
    }

  private:
    bool matching;
    pangulu_handle_t handle{};
    pangulu_matrix_t matrix{};
    pangulu_vector_t x{}, b{};
    Buffer ptr, indices, values, rhs, solution;
    std::vector<int> row_ptr, col_idx, scatter;
    std::vector<double> csc;
    int order = 0;
    int factors = 0, solves = 0;
    double analysis = 0, numeric = 0, backsolve = 0;

    void initialize() {
        if (!m_mat.isCompressed() || m_mat.rows() != m_mat.cols() || m_mat.rows() < 1 || m_mat.rows() >= std::numeric_limits<int>::max() ||
            m_mat.nonZeros() > std::numeric_limits<int>::max())
            throw std::runtime_error("Expected a square compressed matrix with 32-bit Chrono indices");
        order = m_mat.rows();
        const size_t nz = m_mat.nonZeros();
        row_ptr.assign(m_mat.outerIndexPtr(), m_mat.outerIndexPtr() + order + 1);
        col_idx.assign(m_mat.innerIndexPtr(), m_mat.innerIndexPtr() + nz);

        // Build the index permutation once. Only the coefficients change on later steps.
        std::vector<int64_t> offsets(order + 1, 0);
        for (int j : col_idx)
            ++offsets[j + 1];
        for (int j = 0; j < order; ++j)
            offsets[j + 1] += offsets[j];
        auto next = offsets;
        std::vector<int> rows(nz);
        scatter.resize(nz);
        csc.resize(nz);
        for (int i = 0; i < order; ++i) {
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) {
                scatter[k] = static_cast<int>(next[col_idx[k]]++);
                rows[scatter[k]] = i;
            }
        }
        ptr.allocate(offsets.size() * sizeof(int64_t));
        indices.allocate(nz * sizeof(int));
        values.allocate(nz * sizeof(double));
        rhs.allocate(order * sizeof(double));
        solution.allocate(order * sizeof(double));
        ptr.upload(offsets.data(), offsets.size());
        indices.upload(rows.data(), nz);

        check(pangulu_create(0, &handle), "pangulu_create");
        check(pangulu_config_set(handle, PANGULU_REUSE_LEVEL, L2), "reuse");
        check(pangulu_config_set(handle, PANGULU_REORDERING_METHOD, matching ? L1 : L0), "matching");
        check(pangulu_reordering_algo_set(handle, PANGULU_REORDERING_ALGO_ND), "ordering");
        check(pangulu_vector_create(&b, order, rhs.data, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create rhs");
        check(pangulu_vector_create(&x, order, solution.data, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "create solution");
        std::cout << "PanguLU " << PANGULU_VERSION_STRING << " ND-L" << matching << " reuse=L2" << std::endl;
    }

    void execute(pangulu_phase_t phase, double& elapsed) {
        const bool solve = phase == PANGULU_PHASE_SOLVE;
        check(cudaDeviceSynchronize(), "before phase");
        auto start = std::chrono::steady_clock::now();
        check(pangulu_execute(handle, phase, matrix, solve ? x : nullptr, solve ? b : nullptr), "pangulu_execute");
        check(cudaDeviceSynchronize(), "after phase");
        elapsed += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }

    bool FactorizeMatrix(bool) override {
        if (!factors)
            initialize();
        if (order != m_mat.rows() || order != m_mat.cols() || m_mat.nonZeros() != static_cast<int>(csc.size()) ||
            !std::equal(row_ptr.begin(), row_ptr.end(), m_mat.outerIndexPtr()) || !std::equal(col_idx.begin(), col_idx.end(), m_mat.innerIndexPtr()))
            throw std::runtime_error("Sparsity pattern changed during reuse");
        for (size_t k = 0; k < scatter.size(); ++k)
            csc[scatter[k]] = m_mat.valuePtr()[k];
        values.upload(csc.data(), csc.size());
        if (matrix) {
            check(pangulu_matrix_destroy(matrix), "destroy matrix descriptor");
            matrix = nullptr;
        }
        check(pangulu_matrix_create(&matrix, PANGULU_MATRIX_LAYOUT_CSC, order, order, csc.size(), 1, ptr.data, indices.data, values.data, PANGULU_R_64I, PANGULU_R_32I,
                                    PANGULU_R_64F, PANGULU_LU, PANGULU_MEMORY_DEVICE),
              "create matrix");
        if (!factors) {
            execute(PANGULU_PHASE_ANALYSIS, analysis);
            execute(PANGULU_PHASE_NUMERIC_FACTORISATION, numeric);
        } else {
            execute(PANGULU_PHASE_REFACTORISATION, numeric);
        }
        ++factors;
        return true;
    }

    bool SolveSystem() override {
        if (!factors || m_rhs.size() != order)
            throw std::runtime_error("Invalid solver state");
        rhs.upload(m_rhs.data(), order);
        execute(PANGULU_PHASE_SOLVE, backsolve);
        check(cudaMemcpy(m_sol.data(), solution.data, order * sizeof(double), cudaMemcpyDeviceToHost), "download");
        double rel = (m_mat * m_sol - m_rhs).norm() / std::max(1e-30, m_rhs.norm());
        std::cout << "TIMING n=" << order << " nnz=" << csc.size() << " factors=" << factors << " solves=" << ++solves << " analysis=" << analysis << " numeric=" << numeric
                  << " backsolve=" << backsolve << " total=" << analysis + numeric + backsolve << " rel=" << rel << std::endl;
        if (!(rel <= 1e-8))
            throw std::runtime_error("Linear residual exceeds 1e-8");
        return true;
    }
    void PrintErrorMessage() override { throw std::runtime_error("PanguLU solver failure"); }
};
}  // namespace

std::shared_ptr<chrono::ChDirectSolverLS> MakeSolver(bool matching) {
    cudaDeviceProp device{};
    check(cudaSetDevice(0), "select device");
    check(cudaGetDeviceProperties(&device, 0), "device properties");
    std::cout << "device=" << device.name << " threads=" << omp_get_max_threads() << std::endl;
    return chrono_types::make_shared<PanguLUSolver>(matching);
}
