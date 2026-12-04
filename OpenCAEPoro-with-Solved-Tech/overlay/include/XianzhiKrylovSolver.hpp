#ifndef OPENCAEPORO_XIANZHIKRYLOV_SOLVER_HPP
#define OPENCAEPORO_XIANZHIKRYLOV_SOLVER_HPP

#include "LinearSolver.hpp"
#include "XianzhiKrylovAPI.h"

#include <cstdint>
#include <memory>

class XianzhiKrylovSolver final : public LinearSolver
{
public:
    explicit XianzhiKrylovSolver(bool verify, bool cpr = false) : verify(verify), cpr(cpr) {}
    ~XianzhiKrylovSolver() override;

    void SetupParam(const string& dir, const string& file) override;
    void InitParam() override;
    void Allocate(const vector<USI>& rowCapacity, const OCP_USI& maxDim,
                  const USI& blockDim) override;
    void AssembleMat(const vector<vector<USI>>& colId,
                     const vector<vector<OCP_DBL>>& val,
                     const OCP_USI& dim, const USI& blockDim,
                     vector<OCP_DBL>& rhs, vector<OCP_DBL>& u) override;
    OCP_INT Solve() override;
    USI GetNumIters() const override { return 0; }

private:
    struct CudaFree {
        void operator()(void* data) const;
    };
    using DeviceBuffer = std::unique_ptr<void, CudaFree>;

    bool SamePattern(const vector<vector<USI>>& colId, OCP_USI dim) const;
    void SetPattern(const vector<vector<USI>>& colId, OCP_USI dim);
    template<USI Width>
    void PackValues(const vector<vector<OCP_DBL>>& val, OCP_USI dim);
    void DumpBsr3(OCP_USI dim, const vector<OCP_DBL>& rhs) const;
    void ReleaseSolver();
    static DeviceBuffer AllocateDevice(std::size_t bytes);

    string config;
    string dumpPath;
    std::uint64_t dumpOrdinal{49};
    std::uint64_t solveOrdinal{0};
    bool verify;
    bool cpr;
    vector<int> cprRows, cprColumns;
    vector<double> cprMatrix, cprRhs, cprColumnSums;
    void UploadDecoupledSystem(OCP_USI rows, const vector<OCP_DBL>& rhs);
    bool profile{false};
    bool hasDuplicateColumns{false};
    bool rebuiltPattern{false};
    double patternSeconds{0};
    double indexTransferSeconds{0};
    double analysisSeconds{0};
    double packSeconds{0};
    double uploadSeconds{0};
    USI blockWidth{0};
    vector<std::size_t> sourceOffsets;
    vector<USI> sourceColumns;
    vector<std::size_t> blockPositions;
    vector<double> values;
    xianzhikrylov_handle_t solver{nullptr};
    xianzhikrylov_matrix_t matrix{nullptr};
    xianzhikrylov_vector_t rhsVector{nullptr};
    xianzhikrylov_vector_t solutionVector{nullptr};
    DeviceBuffer deviceRows, deviceColumns, deviceDiagonal, deviceValues;
    DeviceBuffer deviceRhs, deviceSolution;
    double* solution{nullptr};
    std::size_t vectorBytes{0};
};

#endif
