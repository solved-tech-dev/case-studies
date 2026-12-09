// Kratos application-side solver adapter. No changes to vendored algorithms.
#include "includes/model_part.h"
#include "includes/variables.h"
#include "spaces/ublas_space.h"
#include "linear_solvers/linear_solver.h"
#include "linear_solvers/amgcl_solver.h"
#include "json/json.hpp"
#include "pybind11/pybind11.h"
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/adapter/block_matrix.hpp>
#include <amgcl/value_type/static_matrix.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/preconditioner/runtime.hpp>
#include <amgcl/solver/runtime.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <linglongamg.h>
#include <cuda_runtime_api.h>
#include <chrono>
#include <algorithm>
#include <limits>
#include <cmath>
#include <climits>
#include <cstdio>
#include <dlfcn.h>
#include <iomanip>
#include <sstream>
#include <set>

namespace KratosBench {
using Json = nlohmann::json;
using Clock = std::chrono::steady_clock;
using Sparse = Kratos::UblasSpace<double, Kratos::CompressedMatrix, Kratos::Vector>;
using Dense = Kratos::UblasSpace<double, Kratos::Matrix, Kratos::Vector>;
using Base = Kratos::LinearSolver<Sparse, Dense>;
using Backend = amgcl::backend::builtin<double>;
using Preconditioner = amgcl::runtime::preconditioner<Backend>;
using Iteration = amgcl::runtime::solver::wrapper<Backend>;
Json Records = Json::array();
int SolverCount = 0;
int FallbackStep = 0;
double FallbackTime = 0.;

double Seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
void Check(bool success, const std::string& message) {
    if (!success) throw std::runtime_error(message);
}
void CudaCheck(cudaError_t status) {
    Check(status == cudaSuccess, cudaGetErrorString(status));
}
std::string Environment(const char* name) {
    const char* value = std::getenv(name);
    Check(value && *value, std::string("Missing environment: ") + name);
    return value;
}
template<class T> T Symbol(void* library, const char* name) {
    void* pointer = dlsym(library, name);
    Check(pointer != nullptr, std::string("Missing SDK entry: ") + name);
    return reinterpret_cast<T>(pointer);
}
void* Library(const char* variable) {
    const std::string path = Environment(variable);
    void* library = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!library) throw std::runtime_error(path + ": " + dlerror());
    return library;
}
uint64_t Hash(const void* data, size_t size, uint64_t hash = 14695981039346656037ull) {
    const auto* bytes = static_cast<const unsigned char*>(data);
    for (size_t i = 0; i < size; ++i) { hash ^= bytes[i]; hash *= 1099511628211ull; }
    return hash;
}
double CpuTime() {
    timespec stamp{};
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &stamp);
    return stamp.tv_sec + stamp.tv_nsec * 1e-9;
}
struct DeviceBuffers {
    std::vector<void*> pointers;
    template<class T> T* Copy(const std::vector<T>& source) {
        void* pointer = nullptr;
        CudaCheck(cudaMalloc(&pointer, source.size() * sizeof(T)));
        pointers.push_back(pointer);
        CudaCheck(cudaMemcpy(pointer, source.data(), source.size() * sizeof(T), cudaMemcpyHostToDevice));
        return static_cast<T*>(pointer);
    }
    ~DeviceBuffers() { for (void* pointer : pointers) cudaFree(pointer); }
};

template<int BlockSize, class Matrix>
void SolveCpuBlock(const Matrix& matrix, size_t n, std::vector<double>& b,
        std::vector<double>& x, const boost::property_tree::ptree& params, Json& record) {
    using Value = std::conditional_t<BlockSize == 1, double, amgcl::static_matrix<double, BlockSize, BlockSize>>;
    using VectorValue = std::conditional_t<BlockSize == 1, double, amgcl::static_matrix<double, BlockSize, 1>>;
    using BlockBackend = amgcl::backend::builtin<Value>;
    using BlockPreconditioner = amgcl::runtime::preconditioner<BlockBackend>;
    using BlockIteration = amgcl::runtime::solver::wrapper<BlockBackend>;
    auto stamp = Clock::now(); const double cpu_start = CpuTime();
    auto pc = std::make_unique<BlockPreconditioner>(matrix, params.get_child("precond"));
    record["setup_s"] = Seconds(stamp); record["setup_cpu_s"] = CpuTime() - cpu_start;
    record["preconditioner_builds"] = 1;
    stamp = Clock::now();
    auto iteration = std::make_unique<BlockIteration>(n/BlockSize, params.get_child("solver"));
    record["solver_workspace_s"] = Seconds(stamp);
    auto bx = boost::make_iterator_range(reinterpret_cast<VectorValue*>(b.data()), reinterpret_cast<VectorValue*>(b.data()) + n/BlockSize);
    auto xx = boost::make_iterator_range(reinterpret_cast<VectorValue*>(x.data()), reinterpret_cast<VectorValue*>(x.data()) + n/BlockSize);
    stamp = Clock::now(); const double solve_cpu_start = CpuTime();
    const auto [iterations, error] = (*iteration)(*pc, bx, xx);
    record["solve_s"] = Seconds(stamp); record["solve_cpu_s"] = CpuTime() - solve_cpu_start;
    record["iterations"] = iterations; record["internal_residual"] = error;
    stamp = Clock::now(); iteration.reset(); pc.reset(); record["destroy_s"] = Seconds(stamp);
}

template<int BlockSize>
void SolveCpu(size_t n, const std::vector<int>& rows, const std::vector<int>& columns,
        const std::vector<double>& values, std::vector<double>& b, std::vector<double>& x,
        const boost::property_tree::ptree& params, Json& record) {
    const auto matrix = std::tie(n, rows, columns, values);
    if constexpr (BlockSize == 1) {
        SolveCpuBlock<1>(matrix, n, b, x, params, record);
    } else {
        // This is the same block view selected by Kratos AMGCLAdaptor.
        const auto blocks = amgcl::adapter::block_matrix<amgcl::static_matrix<double, BlockSize, BlockSize>>(matrix);
        SolveCpuBlock<BlockSize>(blocks, n, b, x, params, record);
    }
}

class BenchSolver : public Base {
public:
    KRATOS_CLASS_POINTER_DEFINITION(BenchSolver);
    BenchSolver(std::string route, std::string settings, std::string label)
        : mRoute(std::move(route)), mSettings(Json::parse(settings)),
          mLabel(std::move(label)), mNumber(++SolverCount) {
        Check(mRoute == "cpu_gmres_amg" || mRoute == "a100_linglong_gmres_amg", "Unsupported route");
        if (mSettings.contains("block_size") && mSettings["block_size"].is_number_integer()) mBlockSize = mSettings["block_size"];
        if (std::getenv("KRATOS_VERIFY_NATIVE")) mpNative = Kratos::make_shared<Kratos::AMGCLSolver<Sparse, Dense>>(Kratos::Parameters(mSettings.dump()));
    }
    bool AdditionalPhysicalDataIsNeeded() override { return true; }
    void ProvideAdditionalData(SparseMatrixType& a, VectorType& x, VectorType& b,
            Kratos::ModelPart::DofsArrayType& dofs, Kratos::ModelPart& part) override {
        mpPart = &part;
        std::set<std::string> variables;
        int count = 0;
        for (auto& dof : dofs) {
            variables.insert(dof.GetVariable().Name());
            if (++count == 64) break;
        }
        mVariables.assign(variables.begin(), variables.end());
        unsigned old_id = dofs.size() ? dofs.begin()->Id() : 0;
        int old_count = -1, count_dofs = 0;
        for (auto& dof : dofs) {
            if (dof.EquationId() >= a.size1()) continue;
            if (dof.Id() != old_id) {
                old_id = dof.Id();
                if (old_count == -1) old_count = count_dofs;
                else if (old_count != count_dofs) { old_count = -1; break; }
                count_dofs = 1;
            } else ++count_dofs;
        }
        if (!(mSettings.contains("block_size") && mSettings["block_size"].is_number_integer()))
            mBlockSize = old_count == -1 || old_count != count_dofs ? 1 : count_dofs;
        if (mpNative) mpNative->ProvideAdditionalData(a,x,b,dofs,part);
    }
    bool Solve(SparseMatrixType& matrix, VectorType& solution, VectorType& rhs) override {
        auto call_start = Clock::now();
        Json record = {{"request", Records.size() + 1}, {"solver_instance", mNumber},
            {"route", mRoute}, {"system_label", mLabel}, {"variables", mVariables},
            {"step", FallbackStep}, {"physical_time", FallbackTime}, {"nonlinear_iteration", 0},
            {"setup_s", 0.}, {"solve_s", 0.}, {"analysis_s", 0.}, {"numeric_prepare_s", 0.},
            {"create_s", 0.}, {"solver_workspace_s", 0.}, {"h2d_s", 0.}, {"d2h_s", 0.},
            {"query_s", 0.}, {"destroy_s", 0.}, {"iterations", nullptr}, {"sdk_status", nullptr},
            {"preconditioner_builds", 0}, {"zero_initial_residual", false}, {"status", "FAIL"}};
        if (mpPart) {
            const auto& info = mpPart->GetProcessInfo();
            record["model_part"] = mpPart->FullName();
            if (info.Has(Kratos::STEP)) record["step"] = info[Kratos::STEP];
            if (info.Has(Kratos::TIME)) record["physical_time"] = info[Kratos::TIME];
            if (info.Has(Kratos::DELTA_TIME)) record["dt"] = info[Kratos::DELTA_TIME];
            if (info.Has(Kratos::NL_ITERATION_NUMBER)) record["nonlinear_iteration"] = info[Kratos::NL_ITERATION_NUMBER];
        }
        try {
            auto stamp = Clock::now();
            const size_t n = matrix.size1(), nnz = matrix.index1_data()[n];
            Check(n % mBlockSize == 0, "Matrix is incompatible with native detected block size");
            record["native_detected_block_size"] = mBlockSize;
            Check(n <= INT_MAX && nnz <= INT_MAX, "CSR exceeds the shared i32 route limit");
            std::vector<int> rows(n + 1), columns(nnz);
            std::vector<double> values(nnz), b(n), x(n);
            for (size_t i = 0; i <= n; ++i) rows[i] = matrix.index1_data()[i];
            for (size_t i = 0; i < nnz; ++i) {
                columns[i] = matrix.index2_data()[i]; values[i] = matrix.value_data()[i];
                Check(std::isfinite(values[i]), "Nonfinite matrix value");
            }
            for (size_t i = 0; i < n; ++i) { b[i] = rhs[i]; x[i] = solution[i]; }
            record["rows"] = n; record["nnz"] = nnz;
            record["extraction_s"] = Seconds(stamp);
            stamp = Clock::now();
            uint64_t pattern = Hash(rows.data(), rows.size()*sizeof(int));
            pattern = Hash(columns.data(), columns.size()*sizeof(int), pattern);
            record["structure_hash_fnv64"] = std::to_string(pattern);
            record["matrix_hash_fnv64"] = std::to_string(Hash(values.data(), values.size()*sizeof(double), pattern));
            record["rhs_hash_fnv64"] = std::to_string(Hash(b.data(), b.size()*sizeof(double)));
            record["x0_hash_fnv64"] = std::to_string(Hash(x.data(), x.size()*sizeof(double)));
            auto norm = [&](const std::vector<double>& vector) {
                double sum = 0.;
                #pragma omp parallel for reduction(+:sum)
                for (size_t i = 0; i < n; ++i) sum += vector[i]*vector[i];
                return std::sqrt(sum);
            };
            auto residual = [&]() {
                double sum = 0.;
                #pragma omp parallel for reduction(+:sum)
                for (size_t i = 0; i < n; ++i) {
                    double value = b[i];
                    for (int j = rows[i]; j < rows[i+1]; ++j) value -= values[j] * x[columns[j]];
                    sum += value * value;
                }
                return std::sqrt(sum);
            };
            const double bnorm = norm(b), initial = residual();
            record["rhs_norm_l2"] = bnorm; record["initial_residual_l2"] = initial;
            record["input_audit_s"] = Seconds(stamp);
            if (initial == 0.) {
                record["zero_initial_residual"] = true;
                record["iterations"] = 0;
            } else if (mRoute.starts_with("cpu_")) {
                boost::property_tree::ptree params;
                if (mSettings.contains("direct_settings")) {
                    std::istringstream stream(mSettings["direct_settings"].dump());
                    boost::property_tree::read_json(stream, params);
                } else {
                    params.put("precond.class", "amg");
                    params.put("precond.coarsening.type", "aggregation");
                    params.put("precond.coarsening.aggr.eps_strong", 0.0);
                    params.put("precond.coarsening.aggr.block_size", 1);
                    params.put("precond.relax.type", "ilu0");
                    params.put("precond.coarse_enough", 1000/mBlockSize);
                    params.put("precond.npre", 1); params.put("precond.npost", 1);
                    params.put("solver.type", "gmres"); params.put("solver.M", 50);
                    params.put("solver.tol", 1e-8); params.put("solver.maxiter", 1000);
                }
                switch (mBlockSize) {
                    case 1: SolveCpu<1>(n,rows,columns,values,b,x,params,record); break;
                    case 2: SolveCpu<2>(n,rows,columns,values,b,x,params,record); break;
                    case 3: SolveCpu<3>(n,rows,columns,values,b,x,params,record); break;
                    case 4: SolveCpu<4>(n,rows,columns,values,b,x,params,record); break;
                    case 6: SolveCpu<6>(n,rows,columns,values,b,x,params,record); break;
                    default: throw std::runtime_error("Unexpected native block size");
                }
            } else {
                SolveGpu(rows, columns, values, b, x, record);
            }
            stamp = Clock::now();
            if (mpNative) {
                Kratos::Vector native_x(solution), native_b(rhs);
                mpNative->Solve(matrix, native_x, native_b);
                double difference = 0., scale = 0.;
                for (size_t i = 0; i < n; ++i) { difference += std::pow(native_x[i]-x[i],2); scale += native_x[i]*native_x[i]; }
                record["native_solution_difference_l2"] = std::sqrt(difference/std::max(scale, 1e-300));
                Check(record["native_solution_difference_l2"].get<double>() < 2e-7, "Native Kratos AMGCL solution mismatch");
            }
            const double final = residual();
            const double relative = bnorm > 0. ? final / bnorm : (final == 0. ? 0. : std::numeric_limits<double>::infinity());
            record["true_residual_l2"] = final;
            record["true_relative_residual"] = std::isfinite(relative) ? Json(relative) : Json(nullptr);
            record["validation_s"] = Seconds(stamp);
            const bool sdk_converged = record.value("sdk_converged", true);
            const bool residual_passed = relative <= 1e-8;
            record["status"] = sdk_converged && residual_passed ? "PASS" : "FAIL";
            if (!sdk_converged) record["error"] = "GPU solver returned without convergence";
            else if (!residual_passed) record["error"] = "Original-system relative residual exceeds 1e-8";
            stamp = Clock::now();
            if (record["status"] == "PASS")
                for (size_t i = 0; i < n; ++i) solution[i] = x[i];
            record["writeback_s"] = Seconds(stamp);
            record["full_s"] = record["setup_s"].get<double>() + record["solve_s"].get<double>();
            record["linear_call_wall_s"] = Seconds(call_start);
            Records.push_back(record);
            if (record["status"] != "PASS") throw std::runtime_error(record["error"].get<std::string>());
            return true;
        } catch (const std::exception& error) {
            if (Records.empty() || Records.back()["request"] != record["request"]) {
                record["error"] = error.what();
                record["linear_call_wall_s"] = Seconds(call_start);
                record["full_s"] = record["setup_s"].get<double>() + record["solve_s"].get<double>();
                Records.push_back(record);
            }
            throw;
        }
    }
private:
    void SolveGpu(const std::vector<int>& rows, const std::vector<int>& columns,
            const std::vector<double>& values, const std::vector<double>& b,
            std::vector<double>& x, Json& record);
    std::string mRoute;
    Json mSettings;
    std::string mLabel;
    int mNumber;
    int mBlockSize = 1;
    Kratos::AMGCLSolver<Sparse,Dense>::Pointer mpNative;
    Kratos::ModelPart* mpPart = nullptr;
    std::vector<std::string> mVariables;
};

void BenchSolver::SolveGpu(const std::vector<int>& rows, const std::vector<int>& columns,
        const std::vector<double>& values, const std::vector<double>& b,
        std::vector<double>& x, Json& record) {
    CudaCheck(cudaSetDevice(0));
    auto stamp = Clock::now();
    record["format_conversion_s"] = Seconds(stamp);
    record["device_matrix_format"] = "CSR";
    record["device_block_size"] = 1;
    record["device_matrix_entries"] = columns.size();
    stamp = Clock::now();
    DeviceBuffers buffers;
    int* dr = buffers.Copy(rows); int* dc = buffers.Copy(columns);
    double* da = buffers.Copy(values); double* db = buffers.Copy(b); double* dx = buffers.Copy(x);
    CudaCheck(cudaDeviceSynchronize()); record["h2d_s"] = Seconds(stamp);
    const int n = b.size();
    Check(mRoute == "a100_linglong_gmres_amg", "Unknown GPU route");
    static void* library = Library("LINGLONGAMG_LIBRARY");
    auto create = Symbol<decltype(&linglongamg_create_from_config)>(library, "linglongamg_create_from_config");
    auto read_csr = Symbol<decltype(&linglongamg_read_csr)>(library, "linglongamg_read_csr");
    auto setup = Symbol<decltype(&linglongamg_setup)>(library, "linglongamg_setup");
    auto solve = Symbol<decltype(&linglongamg_solve)>(library, "linglongamg_solve");
    auto info = Symbol<decltype(&linglongamg_get_solve_info)>(library, "linglongamg_get_solve_info");
    auto destroy = Symbol<decltype(&linglongamg_destroy)>(library, "linglongamg_destroy");
    auto csr_destroy = Symbol<decltype(&linglongamg_csr_destroy)>(library, "linglongamg_csr_destroy");
    auto check = [](int code) { Check(code == 0, "LinglongAMG status=" + std::to_string(code)); };
    linglongamg_handle_t handle = nullptr; linglongamg_csr_t* matrix = nullptr;
    try {
        stamp = Clock::now();
        check(create(&handle, Environment("LINGLONGAMG_CONFIG").c_str()));
        check(read_csr(&matrix, n, n, values.size(), dr, dc, da));
        record["create_s"] = Seconds(stamp);
        CudaCheck(cudaDeviceSynchronize()); stamp = Clock::now();
        int code = setup(handle, matrix);
        CudaCheck(cudaDeviceSynchronize()); record["setup_s"] = Seconds(stamp); check(code);
        record["preconditioner_builds"] = 1;
        linglongamg_vec_t bv{n,db}, xv{n,dx};
        CudaCheck(cudaDeviceSynchronize()); stamp = Clock::now();
        code = solve(handle, &bv, &xv);
        CudaCheck(cudaDeviceSynchronize()); record["solve_s"] = Seconds(stamp); check(code);
        stamp = Clock::now(); linglongamg_solve_info_t statistics{};
        check(info(handle, &statistics)); CudaCheck(cudaDeviceSynchronize());
        record["query_s"] = Seconds(stamp);
        record["iterations"] = statistics.iterations; record["sdk_status"] = statistics.converged;
        record["sdk_converged"] = statistics.converged != 0;
        record["internal_residual"] = statistics.relative_residual;
        record["sdk_setup_ms"] = statistics.setup_ms; record["sdk_solve_ms"] = statistics.solve_ms;
        stamp = Clock::now();
        CudaCheck(cudaMemcpy(x.data(), dx, n*sizeof(double), cudaMemcpyDeviceToHost));
        CudaCheck(cudaDeviceSynchronize()); record["d2h_s"] = Seconds(stamp);
        stamp = Clock::now(); csr_destroy(matrix); matrix = nullptr; check(destroy(handle)); handle = nullptr;
        CudaCheck(cudaDeviceSynchronize()); record["destroy_s"] = Seconds(stamp);
    } catch (...) { if (matrix) csr_destroy(matrix); if (handle) destroy(handle); throw; }
}
} // namespace KratosBench

PYBIND11_MODULE(_kratos_solver_bench, module) {
    namespace py = pybind11;
    using namespace KratosBench;
    py::class_<BenchSolver, BenchSolver::Pointer, Base>(module, "BenchSolver")
        .def(py::init<std::string, std::string, std::string>())
        .def("Solve", &BenchSolver::Solve);
    module.def("records_json", [](){ return Records.dump(); });
    module.def("set_context", [](int step, double time){ FallbackStep = step; FallbackTime = time; });
}
