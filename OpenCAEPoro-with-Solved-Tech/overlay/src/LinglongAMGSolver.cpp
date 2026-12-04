#include "LinglongAMGSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <cuda_runtime_api.h>
#include <linglongamg.h>
#include "UtilError.hpp"
#include "SolverTiming.hpp"

namespace {
static_assert(std::is_same<OCP_DBL, linglongamg_real_t>::value,
              "LinglongAMG must use the FP64 SDK");
static_assert(sizeof(int) == 4, "LinglongAMG requires int32 CSR indices");

void CheckCuda(cudaError_t status, const char* phase)
{
    if (status != cudaSuccess)
        throw std::runtime_error(string(phase) + ": " + cudaGetErrorString(status));
}
void CheckAMG(linglongamg_status_t status, const char* phase)
{
    if (status != LINGLONGAMG_STATUS_SUCCESS)
        throw std::runtime_error(string(phase) + ": " + linglongamg_status_string(status)
                                 + " (status=" + std::to_string(int(status)) + ")");
}

// The opaque matrix borrows device arrays. Destroy the solver first, then the
// descriptor, then its storage, on both success and exceptions.
struct DeviceSystem {
    linglongamg_handle_t solver = nullptr;
    linglongamg_csr_t* matrix = nullptr;
    int *rows = nullptr, *columns = nullptr;
    OCP_DBL *values = nullptr, *rhs = nullptr, *solution = nullptr;

    ~DeviceSystem()
    {
        if (solver) {
            const auto status = linglongamg_destroy(solver);
            if (status != LINGLONGAMG_STATUS_SUCCESS)
                std::cerr << "[OCP_LINGLONGAMG] destroy: "
                          << linglongamg_status_string(status) << std::endl;
        }
        if (matrix) linglongamg_csr_destroy(matrix);
        for (void* p : {static_cast<void*>(rows), static_cast<void*>(columns),
                        static_cast<void*>(values), static_cast<void*>(rhs),
                        static_cast<void*>(solution)}) {
            if (p) {
                const auto status = cudaFree(p);
                if (status != cudaSuccess)
                    std::cerr << "[OCP_LINGLONGAMG] free: "
                              << cudaGetErrorString(status) << std::endl;
            }
        }
    }
    DeviceSystem() = default;
    DeviceSystem(const DeviceSystem&) = delete;
    DeviceSystem& operator=(const DeviceSystem&) = delete;
};

template<class T>
void Upload(T*& device, const vector<T>& host)
{
    const size_t bytes = host.size() * sizeof(T);
    CheckCuda(cudaMalloc(reinterpret_cast<void**>(&device), bytes), "allocate");
    CheckCuda(cudaMemcpy(device, host.data(), bytes, cudaMemcpyHostToDevice), "upload");
}

// Compute against OpenCAEPoro's original rows, independently of CSR conversion.
long double Residual(const vector<vector<USI>>& columns,
                     const vector<vector<OCP_DBL>>& values,
                     const vector<OCP_DBL>& b, const vector<OCP_DBL>& x)
{
    long double norm = 0;
    for (size_t i = 0; i < b.size(); ++i) {
        long double r = b[i];
        for (size_t j = 0; j < columns[i].size(); ++j)
            r -= static_cast<long double>(values[i][j]) * x[columns[i][j]];
        norm = std::hypot(norm, r);
    }
    return norm;
}
long double Norm(const vector<OCP_DBL>& v)
{
    long double norm = 0;
    for (auto x : v) norm = std::hypot(norm, static_cast<long double>(x));
    return norm;
}
}

void LinglongAMGSolver::InitParam()
{
    iterations = 0;
    const char* env = std::getenv("OCP_LINGLONGAMG_VERIFY");
    verify = env && string(env) == "1";
}

void LinglongAMGSolver::SetupParam(const string&, const string&)
{
    InitParam();
    const char* path = std::getenv("OCP_LINGLONGAMG_CONFIG");
    if (!path || !*path)
        OCP_ABORT("Set OCP_LINGLONGAMG_CONFIG to a LinglongAMG parameter JSON");
    configPath = path;
    if (!std::ifstream(configPath).good())
        OCP_ABORT("Cannot read LinglongAMG config: " + configPath);
}

void LinglongAMGSolver::Allocate(const vector<USI>&, const OCP_USI& maxDim,
                                const USI& blockDim)
{
    if (blockDim != 1 || maxDim > static_cast<OCP_USI>(std::numeric_limits<int>::max()))
        OCP_ABORT("LinglongAMG requires scalar systems within int32 index limits");
    rowPtr.reserve(static_cast<size_t>(maxDim) + 1);
}

void LinglongAMGSolver::AssembleMat(const vector<vector<USI>>& colId,
                                   const vector<vector<OCP_DBL>>& val,
                                   const OCP_USI& dim, const USI& blockDim,
                                   vector<OCP_DBL>& rhs, vector<OCP_DBL>& u)
{
    solutionTarget = nullptr;
    iterations = 0;
    if (blockDim != 1 || dim == 0 || dim > static_cast<OCP_USI>(std::numeric_limits<int>::max())
        || colId.size() < dim || val.size() < dim || rhs.size() < dim || u.size() < dim)
        OCP_ABORT("Invalid scalar system passed to LinglongAMG");

    rowPtr.clear(); columns.clear(); values.clear();
    rowPtr.push_back(0);
    vector<std::pair<int, OCP_DBL>> row;
    for (OCP_USI i = 0; i < dim; ++i) {
        if (colId[i].size() != val[i].size() || colId[i].empty())
            OCP_ABORT("Invalid row in LinglongAMG scalar system");
        row.clear();
        for (size_t j = 0; j < colId[i].size(); ++j) {
            if (colId[i][j] >= dim || !std::isfinite(val[i][j]))
                OCP_ABORT("Invalid column/value in LinglongAMG scalar system");
            row.emplace_back(static_cast<int>(colId[i][j]), val[i][j]);
        }
        // Internal rows start with the diagonal; the SDK needs sorted columns.
        std::sort(row.begin(), row.end(), [](const auto& a, const auto& b) {
            return a.first < b.first;
        });
        for (const auto& entry : row) {
            if (columns.size() > static_cast<size_t>(rowPtr.back())
                && columns.back() == entry.first) {
                values.back() += entry.second;
                if (!std::isfinite(values.back())) OCP_ABORT("Nonfinite CSR sum");
            } else {
                if (columns.size() == static_cast<size_t>(std::numeric_limits<int>::max()))
                    OCP_ABORT("LinglongAMG CSR NNZ exceeds INT_MAX");
                columns.push_back(entry.first);
                values.push_back(entry.second);
            }
        }
        rowPtr.push_back(static_cast<int>(columns.size()));
        if (!std::isfinite(rhs[i]) || !std::isfinite(u[i]))
            OCP_ABORT("Nonfinite RHS/initial solution for LinglongAMG");
    }
    // Use only active rows (the number of open wells may change). Never change b
    // or synthesize a right-hand side, and retain the simulator's initial guess.
    rhsValues.assign(rhs.begin(), rhs.begin() + dim);
    initialSolution.assign(u.begin(), u.begin() + dim);
    solutionTarget = &u;
    originalColumns = &colId;
    originalValues = &val;
}

OCP_INT LinglongAMGSolver::Solve()
{
    if (!solutionTarget) OCP_ABORT("LinglongAMG Solve called before AssembleMat");
    try {
        const auto preparationStart = ocp_timing::Clock::now();
        DeviceSystem gpu;
        if (!deviceReported) {
            int device = 0;
            cudaDeviceProp properties{};
            CheckCuda(cudaGetDevice(&device), "get device");
            CheckCuda(cudaGetDeviceProperties(&properties, device), "get device properties");
            std::cout << "[OCP_LINGLONGAMG] CUDA_device=" << device
                      << " name=" << properties.name << std::endl;
            deviceReported = true;
        }
        CheckAMG(linglongamg_create_from_config(&gpu.solver, configPath.c_str()), "create");
        Upload(gpu.rows, rowPtr);
        Upload(gpu.columns, columns);
        Upload(gpu.values, values);
        Upload(gpu.rhs, rhsValues);
        Upload(gpu.solution, initialSolution);
        const int n = static_cast<int>(rhsValues.size());
        CheckAMG(linglongamg_read_csr(&gpu.matrix, n, n, static_cast<int>(values.size()),
                                    gpu.rows, gpu.columns, gpu.values), "read_csr");
        CheckCuda(cudaDeviceSynchronize(), "before setup synchronize");
        const double preparationSeconds = ocp_timing::Seconds(preparationStart);
        const double sinceStartBeforeSetup = ocp_timing::Seconds(ocp_timing::Origin());
        const auto setupStart = ocp_timing::Clock::now();
        CheckAMG(linglongamg_setup(gpu.solver, gpu.matrix), "setup");
        CheckCuda(cudaDeviceSynchronize(), "setup synchronize");
        const double setupSeconds = ocp_timing::Seconds(setupStart);
        linglongamg_vec_t b{n, gpu.rhs}, x{n, gpu.solution};
        const auto solveStart = ocp_timing::Clock::now();
        CheckAMG(linglongamg_solve(gpu.solver, &b, &x), "solve");
        CheckCuda(cudaDeviceSynchronize(), "solve synchronize");
        const double solveSeconds = ocp_timing::Seconds(solveStart);
        const auto queryStart = ocp_timing::Clock::now();
        linglongamg_solve_info_t info{};
        // This SDK commits its pending device solution only on successful query.
        CheckAMG(linglongamg_get_solve_info(gpu.solver, &info), "get_solve_info");
        CheckCuda(cudaDeviceSynchronize(), "query synchronize");
        const double querySeconds = ocp_timing::Seconds(queryStart);
        const auto downloadStart = ocp_timing::Clock::now();
        if (info.iterations >= 0) iterations = static_cast<USI>(info.iterations);
        if (!info.converged || info.iterations < 0 || !std::isfinite(info.final_residual))
            throw std::runtime_error("solve did not converge; iterations="
                                     + std::to_string(info.iterations));
        vector<OCP_DBL> result(n);
        CheckCuda(cudaMemcpy(result.data(), gpu.solution, result.size() * sizeof(OCP_DBL),
                             cudaMemcpyDeviceToHost), "download solution");
        for (auto v : result)
            if (!std::isfinite(v)) throw std::runtime_error("Nonfinite solution");
        // Copy into the existing vector; preserve its storage and inactive rows.
        std::copy(result.begin(), result.end(), solutionTarget->begin());

        const double downloadSeconds = ocp_timing::Seconds(downloadStart);
        const auto verifyStart = ocp_timing::Clock::now();
        std::ostringstream log;
        log << std::scientific << std::setprecision(12)
            << "[OCP_LINGLONGAMG] rows=" << n << " nnz=" << values.size()
            << " iterations=" << iterations << " converged=" << info.converged
            << " sdk_relative_residual=" << info.relative_residual << " wrote_back=1";
        if (verify) {
            vector<OCP_DBL> committed(solutionTarget->begin(), solutionTarget->begin() + n);
            vector<OCP_DBL> change(n);
            for (int i = 0; i < n; ++i) change[i] = committed[i] - initialSolution[i];
            const long double before = Residual(*originalColumns, *originalValues,
                                                rhsValues, initialSolution);
            const long double after = Residual(*originalColumns, *originalValues,
                                               rhsValues, committed);
            const long double bnorm = Norm(rhsValues);
            log << " initial_u_l2=" << Norm(initialSolution)
                << " update_l2=" << Norm(change) << " residual_l2=" << after
                << " true_rel_rhs=" << (bnorm > 0 ? after / bnorm : after)
                << " true_rel_initial=" << (before > 0 ? after / before : after);
        }
        if (ocp_timing::Enabled()) {
            log << " preparation_s=" << preparationSeconds
                << " setup_s=" << setupSeconds << " solve_s=" << solveSeconds
                << " query_s=" << querySeconds << " download_s=" << downloadSeconds
                << " verify_s=" << ocp_timing::Seconds(verifyStart)
                << " before_setup_since_start_s=" << sinceStartBeforeSetup
                << " sdk_setup_s=" << info.setup_ms/1000.0
                << " sdk_solve_s=" << info.solve_ms/1000.0;
        }
        std::cout << log.str() << std::endl;
        return static_cast<OCP_INT>(iterations);
    } catch (const std::exception& e) {
        // IMPEC's original caller ignores negative solver returns and consumes u.
        // Stop on failure after RAII cleanup instead of advancing with a stale u.
        OCP_ABORT(string("LinglongAMG: ") + e.what());
    }
}
