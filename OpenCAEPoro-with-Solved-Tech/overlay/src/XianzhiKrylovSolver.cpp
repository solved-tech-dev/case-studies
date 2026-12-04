#include "XianzhiKrylovSolver.hpp"

#include "UtilError.hpp"
#if WITH_FASPCPR
#include "FaspSolver.hpp"
#include "CPRDecoupling.hpp"
#include <limits>
#endif

#include <cuda_runtime_api.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>

namespace {
constexpr int deviceId = 0;
using Clock = std::chrono::steady_clock;

double SecondsSince(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void CheckCuda(cudaError_t status, const char* call)
{
    if (status != cudaSuccess) {
        OCP_ABORT(string("XianzhiKrylov ") + call + ": " + cudaGetErrorString(status));
    }
}

void CheckSolver(xianzhikrylov_status_t status, xianzhikrylov_status_t expected,
                 const char* phase, xianzhikrylov_handle_t solver)
{
    if (status != expected) {
        if (solver) {
            xianzhikrylov_print_info(solver);
            std::fflush(stdout);
        }
        OCP_ABORT(string("XianzhiKrylov ") + phase + " returned status " +
                  std::to_string(status));
    }
}
}

void XianzhiKrylovSolver::CudaFree::operator()(void* data) const
{
    cudaFree(data);
}

XianzhiKrylovSolver::DeviceBuffer XianzhiKrylovSolver::AllocateDevice(std::size_t bytes)
{
    void* pointer = nullptr;
    CheckCuda(cudaMalloc(&pointer, bytes), "cudaMalloc");
    return DeviceBuffer(pointer);
}

XianzhiKrylovSolver::~XianzhiKrylovSolver()
{
    ReleaseSolver();
}

void XianzhiKrylovSolver::ReleaseSolver()
{
    if (solver) xianzhikrylov_destroy(solver);
    if (matrix) xianzhikrylov_matrix_destroy(matrix);
    if (rhsVector) xianzhikrylov_vector_destroy(rhsVector);
    if (solutionVector) xianzhikrylov_vector_destroy(solutionVector);
    solver = nullptr;
    matrix = nullptr;
    rhsVector = nullptr;
    solutionVector = nullptr;
}

void XianzhiKrylovSolver::SetupParam(const string&, const string& file)
{
    config = file;
    if (const char* path = std::getenv("OCP_BSR3_DUMP")) dumpPath = path;
    if (const char* ordinal = std::getenv("OCP_BSR3_DUMP_CALL")) {
        char* end = nullptr;
        dumpOrdinal = std::strtoull(ordinal, &end, 10);
        if (!dumpOrdinal || end == ordinal || *end || *ordinal == '-') {
            OCP_ABORT("OCP_BSR3_DUMP_CALL must be a positive solve number");
        }
    }
    const char* setting = std::getenv("OCP_PROFILE_XIANZHIKRYLOV");
    profile = setting && string(setting) == "1";
}

void XianzhiKrylovSolver::InitParam()
{
    CheckCuda(cudaSetDevice(deviceId), "cudaSetDevice");
    const auto status = xianzhikrylov_create(deviceId, &solver);
    CheckSolver(status, XIANZHIKRYLOV_SUCCESS, "create", solver);
    CheckSolver(xianzhikrylov_config_set(solver, XIANZHIKRYLOV_CONFIG_FILE, config.c_str()),
                XIANZHIKRYLOV_SUCCESS, "config_set", solver);
}

void XianzhiKrylovSolver::Allocate(const vector<USI>& rowCapacity, const OCP_USI& maxDim,
                                  const USI& blockDim)
{
    blockWidth = blockDim;
    const auto entries = std::accumulate(rowCapacity.begin(), rowCapacity.end(), std::size_t{0});
    sourceOffsets.reserve(static_cast<std::size_t>(maxDim) + 1);
    sourceColumns.reserve(entries);
    blockPositions.reserve(entries);
    values.reserve(entries * blockWidth * blockWidth);
}

bool XianzhiKrylovSolver::SamePattern(const vector<vector<USI>>& colId, OCP_USI dim) const
{
    if (sourceOffsets.size() != static_cast<std::size_t>(dim) + 1) return false;
    bool same = true;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(&&: same) if(dim >= 65536)
#endif
    for (OCP_USI row = 0; row < dim; ++row) {
        const auto offset = sourceOffsets[row];
        const auto& column = colId[row];
        same = same && (column.size() == sourceOffsets[row + 1] - offset) &&
               std::equal(column.begin(), column.end(), sourceColumns.begin() + offset);
    }
    return same;
}

void XianzhiKrylovSolver::SetPattern(const vector<vector<USI>>& colId, OCP_USI dim)
{
    sourceOffsets.resize(static_cast<std::size_t>(dim) + 1);
    sourceColumns.clear();
    sourceOffsets[0] = 0;
    hasDuplicateColumns = false;
    vector<std::uint64_t> rows(dim + 1), columns, diagonal(dim);
    columns.reserve(sourceColumns.capacity());
    vector<std::size_t> order;
    for (OCP_USI row = 0; row < dim; ++row) {
        const auto& rowColumns = colId[row];
        const auto offset = sourceColumns.size();
        sourceColumns.insert(sourceColumns.end(), rowColumns.begin(), rowColumns.end());
        sourceOffsets[row + 1] = sourceColumns.size();
        blockPositions.resize(sourceColumns.size());
        order.resize(rowColumns.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::sort(order.begin(), order.end(),
                  [&](std::size_t a, std::size_t b) { return rowColumns[a] < rowColumns[b]; });
        bool foundDiagonal = false;
        for (std::size_t k : order) {
            const USI col = rowColumns[k];
            if (col >= dim) OCP_ABORT("Column outside the active OpenCAEPoro matrix");
            if (columns.size() == rows[row] || columns.back() != col) {
                columns.push_back(col);
            } else {
                hasDuplicateColumns = true;
            }
            blockPositions[offset + k] = columns.size() - 1;
            if (col == row) {
                diagonal[row] = columns.size() - 1;
                foundDiagonal = true;
            }
        }
        if (!foundDiagonal) OCP_ABORT("XianzhiKrylov BSR requires a diagonal block in each row");
        rows[row + 1] = columns.size();
    }
    values.resize(columns.size() * blockWidth * blockWidth);
    if (cpr) {
#if WITH_FASPCPR
        if (columns.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            OCP_ABORT("CPR pressure CSR exceeds the int32 entry limit");
        cprRows.assign(rows.begin(), rows.end());
        cprColumns.assign(columns.begin(), columns.end());
        cprMatrix.resize(values.size());
        cprRhs.resize(static_cast<std::size_t>(dim) * 3);
        cprColumnSums.resize(static_cast<std::size_t>(dim) * 9);
#else
        OCP_ABORT("XianzhiKrylov CPR requires OCP built with FASPCPR decoupling");
#endif
    }

    ReleaseSolver();
    InitParam();
    const auto indexStart = Clock::now();
    auto uploadIndices = [](const vector<std::uint64_t>& indices) {
        const auto bytes = indices.size() * sizeof(std::uint64_t);
        auto device = AllocateDevice(bytes);
        CheckCuda(cudaMemcpy(device.get(), indices.data(), bytes, cudaMemcpyHostToDevice),
                  "upload BSR indices");
        return device;
    };
    deviceRows = uploadIndices(rows);
    deviceColumns = uploadIndices(columns);
    deviceDiagonal = uploadIndices(diagonal);
    indexTransferSeconds = SecondsSince(indexStart);
    const auto valueBytes = values.size() * sizeof(double);
    deviceValues = AllocateDevice(valueBytes);
    const auto vectorLength = static_cast<std::int64_t>(dim) * blockWidth;
    vectorBytes = vectorLength * sizeof(double);
    deviceRhs = AllocateDevice(vectorBytes);
    deviceSolution = AllocateDevice(vectorBytes);

    xianzhikrylov_matrix_data_t data{};
    data.abi_version = XIANZHIKRYLOV_ABI_VERSION;
    data.struct_size = sizeof(data);
    data.format = XIANZHIKRYLOV_BSR;
    data.value_type = XIANZHIKRYLOV_FP64;
    data.index_type = XIANZHIKRYLOV_INDEX_I64;
    data.block_size = blockWidth;
    data.block_layout = XIANZHIKRYLOV_BLOCK_ROW_MAJOR;
    data.memory_space = XIANZHIKRYLOV_DEVICE;
    data.device_id = deviceId;
    data.rows = dim;
    data.columns = dim;
    data.entries = columns.size();
    data.row_offsets = {deviceRows.get(), rows.size() * sizeof(std::uint64_t)};
    data.column_indices = {deviceColumns.get(), columns.size() * sizeof(std::uint64_t)};
    data.diagonal_positions = {deviceDiagonal.get(), diagonal.size() * sizeof(std::uint64_t)};
    data.values = {deviceValues.get(), valueBytes};
    CheckSolver(xianzhikrylov_matrix_create(&matrix, &data), XIANZHIKRYLOV_SUCCESS,
                "matrix_create", solver);
    CheckSolver(xianzhikrylov_vector_create(&rhsVector, vectorLength, deviceRhs.get(),
                                           XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE),
                XIANZHIKRYLOV_SUCCESS, "RHS vector_create", solver);
    CheckSolver(xianzhikrylov_vector_create(&solutionVector, vectorLength, deviceSolution.get(),
                                           XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE),
                XIANZHIKRYLOV_SUCCESS, "solution vector_create", solver);
    const auto analysisStart = Clock::now();
    CheckSolver(xianzhikrylov_execute(solver, XIANZHIKRYLOV_PHASE_ANALYSIS, matrix, nullptr,
                                     nullptr),
                XIANZHIKRYLOV_SUCCESS, "analysis", solver);
    analysisSeconds = SecondsSince(analysisStart);
}

template<USI Width>
void XianzhiKrylovSolver::PackValues(const vector<vector<OCP_DBL>>& val, OCP_USI dim)
{
    constexpr USI blockEntries = Width * Width;
    if (hasDuplicateColumns) std::fill(values.begin(), values.end(), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(dim >= 65536)
#endif
    for (OCP_USI row = 0; row < dim; ++row) {
        const auto offset = sourceOffsets[row];
        const auto count = sourceOffsets[row + 1] - offset;
        for (std::size_t k = 0; k < count; ++k) {
            double* packed = values.data() + blockPositions[offset + k] * blockEntries;
            const double* assembled = val[row].data() + k * blockEntries;
            if (hasDuplicateColumns) {
                for (USI j = 0; j < blockEntries; ++j) packed[j] += assembled[j];
            } else {
                std::copy_n(assembled, blockEntries, packed);
            }
        }
    }
}

void XianzhiKrylovSolver::DumpBsr3(OCP_USI dim, const vector<OCP_DBL>& rhs) const
{
    if (blockWidth != 3) OCP_ABORT("OCP_BSR3_DUMP requires a BSR3 system");
    const std::uint64_t entries = values.size() / 9;
    vector<std::uint64_t> rows(static_cast<std::size_t>(dim) + 1);
    vector<std::uint64_t> columns(entries), diag(dim);
    auto download = [](vector<std::uint64_t>& host, const DeviceBuffer& device) {
        CheckCuda(cudaMemcpy(host.data(), device.get(), host.size() * sizeof(std::uint64_t),
                             cudaMemcpyDeviceToHost), "read BSR3 dump structure");
    };
    download(rows, deviceRows);
    download(columns, deviceColumns);
    download(diag, deviceDiagonal);

    const string temporary = dumpPath + ".partial";
    std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
    const std::uint64_t header[] = {1, 3, dim, entries, solveOrdinal};
    auto write = [&](const void* data, std::size_t bytes) {
        output.write(static_cast<const char*>(data), bytes);
    };
    write("OCPBSR3", 8);
    write(header, sizeof(header));
    write(rows.data(), rows.size() * sizeof(std::uint64_t));
    write(columns.data(), columns.size() * sizeof(std::uint64_t));
    write(diag.data(), diag.size() * sizeof(std::uint64_t));
    write(values.data(), values.size() * sizeof(double));
    write(rhs.data(), vectorBytes);
    output.close();
    if (!output || std::rename(temporary.c_str(), dumpPath.c_str()) != 0) {
        OCP_ABORT("Failed to write BSR3 system to " + dumpPath);
    }
    std::printf("OCP_BSR3_DUMP call=%llu rows=%llu blocks=%llu file=%s\n",
                static_cast<unsigned long long>(solveOrdinal),
                static_cast<unsigned long long>(dim),
                static_cast<unsigned long long>(entries), dumpPath.c_str());
    std::fflush(stdout);
}

void XianzhiKrylovSolver::UploadDecoupledSystem(OCP_USI rows, const vector<OCP_DBL>& rhs)
{
#if WITH_FASPCPR
    ocp_cpr::TransformBsr3(cprRows,cprColumns,values,rhs,cprMatrix,cprRhs,cprColumnSums);
    static bool audited=false;
    if(!audited && std::getenv("OCP_CPR_VALIDATE_HOST")) {
        ocp_cpr::ValidateAgainstLegacy(cprRows,cprColumns,values,rhs,cprMatrix,cprRhs);
        audited=true;
    }
    const auto packed = Clock::now();
    CheckCuda(cudaMemcpy(deviceValues.get(), cprMatrix.data(), values.size()*sizeof(double),cudaMemcpyHostToDevice),"upload decoupled matrix");
    CheckCuda(cudaMemcpy(deviceRhs.get(),cprRhs.data(),vectorBytes,cudaMemcpyHostToDevice),"upload decoupled RHS");
    uploadSeconds=SecondsSince(packed);
#else
    OCP_ABORT("XianzhiKrylov CPR requires OCP built with FASPCPR decoupling");
#endif
}

void XianzhiKrylovSolver::AssembleMat(const vector<vector<USI>>& colId,
                                     const vector<vector<OCP_DBL>>& val,
                                     const OCP_USI& dim, const USI&,
                                     vector<OCP_DBL>& rhs, vector<OCP_DBL>& u)
{
    if (dim == 0) OCP_ABORT("Cannot solve an empty OpenCAEPoro matrix");
    const auto patternStart = Clock::now();
    indexTransferSeconds = analysisSeconds = 0;
    rebuiltPattern = !SamePattern(colId, dim);
    if (rebuiltPattern) SetPattern(colId, dim);
    patternSeconds = SecondsSince(patternStart);
    const auto packStart = Clock::now();
    if (blockWidth == 3) {
        PackValues<3>(val, dim);
    } else {
        PackValues<4>(val, dim);
    }
    packSeconds = SecondsSince(packStart);
    if (!dumpPath.empty() && ++solveOrdinal == dumpOrdinal) DumpBsr3(dim, rhs);
    const auto uploadStart = Clock::now();
    if (cpr) {
        UploadDecoupledSystem(dim, rhs);
        packSeconds += SecondsSince(uploadStart) - uploadSeconds;
        solution = u.data();
        return;
    }
    CheckCuda(cudaMemcpy(deviceValues.get(), values.data(), values.size() * sizeof(double),
                         cudaMemcpyHostToDevice), "upload matrix values");
    CheckCuda(cudaMemcpy(deviceRhs.get(), rhs.data(), vectorBytes, cudaMemcpyHostToDevice),
              "upload RHS");
    uploadSeconds = SecondsSince(uploadStart);
    solution = u.data();
}

OCP_INT XianzhiKrylovSolver::Solve()
{
    const auto numericStart = Clock::now();
    CheckSolver(xianzhikrylov_execute(solver, XIANZHIKRYLOV_PHASE_NUMERIC_PREPARE, matrix,
                                     nullptr, nullptr),
                XIANZHIKRYLOV_SUCCESS, "numeric_prepare", solver);
    CheckCuda(cudaDeviceSynchronize(), "numeric timing boundary");
    const double numericSeconds = SecondsSince(numericStart);
    const auto solveStart = Clock::now();
    const auto status = xianzhikrylov_execute(solver, XIANZHIKRYLOV_PHASE_SOLVE, matrix,
                                              solutionVector, rhsVector);
    CheckCuda(cudaDeviceSynchronize(), "solve timing boundary");
    const double solveSeconds = SecondsSince(solveStart);
    static const bool cutOnLimit = std::getenv("OCP_FIM_CUT_ON_LINEAR_LIMIT") != nullptr;
    if (cutOnLimit && blockWidth == 3 &&
        (status == XIANZHIKRYLOV_MAX_ITERATIONS || status == XIANZHIKRYLOV_STAGNATED)) {
        xianzhikrylov_print_info(solver);
        return OCP_LINEAR_STEP_REJECTED;
    }
    CheckSolver(status, XIANZHIKRYLOV_CONVERGED, "solve", solver);
    if (verify) xianzhikrylov_print_info(solver);
    const auto downloadStart = Clock::now();
    CheckCuda(cudaMemcpy(solution, deviceSolution.get(), vectorBytes, cudaMemcpyDeviceToHost),
              "download solution");
    const double downloadSeconds = SecondsSince(downloadStart);
    if (verify && cpr) {
        long double r2=0,b2=0;
        for (std::size_t i=0;i<cprRows.size()-1;++i) for(int a=0;a<3;++a) {
            long double r=cprRhs[i*3+a];
            for(int k=cprRows[i];k<cprRows[i+1];++k) for(int j=0;j<3;++j)
                r-=static_cast<long double>(cprMatrix[std::size_t(k)*9+a*3+j])*solution[std::size_t(cprColumns[k])*3+j];
            r2+=r*r; b2+=static_cast<long double>(cprRhs[i*3+a])*cprRhs[i*3+a];
        }
        std::printf("OCP_CPR_DECOUPLED_CHECK norm_b=%.12Le norm_r=%.12Le relative_l2=%.12Le\n",std::sqrt(b2),std::sqrt(r2),b2>0?std::sqrt(r2/b2):std::sqrt(r2));
    }
    if (profile) {
        std::printf("OCP_XK_PHASE block_size=%u blocks=%zu rebuilt=%d "
                             "pattern_s=%.6f index_h2d_s=%.6f analysis_s=%.6f "
                             "pack_s=%.6f h2d_s=%.6f numeric_s=%.6f solve_s=%.6f "
                             "d2h_s=%.6f\n",
                     blockWidth, values.size() / (blockWidth * blockWidth), int(rebuiltPattern),
                     patternSeconds, indexTransferSeconds, analysisSeconds, packSeconds,
                     uploadSeconds, numericSeconds, solveSeconds, downloadSeconds);
        std::fflush(stdout);
    }
    // The public SDK returns a convergence status. Iterations are printed in verification runs.
    return 0;
}
