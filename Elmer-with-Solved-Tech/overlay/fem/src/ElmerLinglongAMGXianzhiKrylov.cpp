/* Single-process FP64 CSR adapters. Elmer retains assembly and scaling. */
#include "ElmerLinglongAMGXianzhiKrylov.h"
#include "ElmerCampaignObserve.h"
#include <cuda_runtime_api.h>
#ifdef HAVE_LINGLONGAMG
#include <linglongamg.h>
#endif
#ifdef HAVE_XIANZHIKRYLOV
#include <XianzhiKrylovAPI.h>
#endif
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
const char *backend_name(int backend) {
  if (backend == ELMER_LINGLONGAMG) return "LinglongAMG";
  if (backend == ELMER_XIANZHIKRYLOV) return "XianzhiKrylov";
  throw std::runtime_error("Unknown LinglongAMG/XianzhiKrylov backend");
}
void check_cuda(cudaError_t status, const char *operation) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}
#ifdef HAVE_LINGLONGAMG
static_assert(std::is_same<linglongamg_real_t, double>::value, "LinglongAMG must use FP64");
void check_linglongamg(linglongamg_status_t status, const char *operation) {
  if (status != LINGLONGAMG_STATUS_SUCCESS)
    throw std::runtime_error(std::string("LinglongAMG ") + operation + ": " + linglongamg_status_string(status));
}
#endif
#ifdef HAVE_XIANZHIKRYLOV
void check_xianzhikrylov(xianzhikrylov_status_t status, const char *operation, bool solve = false) {
  const int expected = solve ? XIANZHIKRYLOV_CONVERGED : XIANZHIKRYLOV_SUCCESS;
  if (status != expected) ElmerCampaignStatus(status,0,-1);
  if (status != expected)
    throw std::runtime_error(std::string("XianzhiKrylov ") + operation + " status=" + std::to_string(status));
}
#endif

#ifdef HAVE_XIANZHIKRYLOV
void campaign_xianzhikrylov_info(void *handle) {
  xianzhikrylov_print_info(static_cast<xianzhikrylov_handle_t>(handle));
}
#endif

template<class Value> struct DeviceBuffer {
  Value *data = nullptr;
  DeviceBuffer() = default;
  DeviceBuffer(const DeviceBuffer &) = delete;
  DeviceBuffer &operator=(const DeviceBuffer &) = delete;
  ~DeviceBuffer() { if (data) cudaFree(data); }
  void allocate(std::size_t count) {
    check_cuda(cudaMalloc(reinterpret_cast<void **>(&data), count * sizeof(Value)), "Allocate device buffer");
  }
  void upload(const Value *source, std::size_t count) {
    check_cuda(cudaMemcpy(data, source, count * sizeof(Value), cudaMemcpyHostToDevice), "Upload device buffer");
  }
};

struct Session {
  int backend, device, rows = 0, nonzeros = 0;
  std::string configuration, configuration_contents;
  std::vector<int> original_rows, original_columns, row_offsets, column_indices, ordering;
  std::vector<double> values,current_values_buffer,result_buffer;
  DeviceBuffer<int> device_rows, device_columns;
  DeviceBuffer<double> device_values, device_rhs, device_solution;
  std::size_t structures = 0, preparations = 0, solves = 0;
#ifdef HAVE_LINGLONGAMG
  linglongamg_handle_t linglongamg_handle = nullptr;
  linglongamg_csr_t *linglongamg_matrix = nullptr;
#endif
#ifdef HAVE_XIANZHIKRYLOV
  xianzhikrylov_handle_t xianzhikrylov_handle = nullptr;
  xianzhikrylov_matrix_t xianzhikrylov_matrix = nullptr;
  xianzhikrylov_vector_t xianzhikrylov_rhs = nullptr, xianzhikrylov_solution = nullptr;
#endif
  Session(int selected_backend, int selected_device) : backend(selected_backend), device(selected_device) {}
  ~Session() {
    // SDK descriptors/handles borrow the arrays; destroy them before the arrays.
    cudaSetDevice(device);
#ifdef HAVE_LINGLONGAMG
    if (linglongamg_handle) linglongamg_destroy(linglongamg_handle);
#endif
#ifdef HAVE_XIANZHIKRYLOV
    if (xianzhikrylov_handle) xianzhikrylov_destroy(xianzhikrylov_handle);
#endif
    clear_matrix();
  }
  void clear_matrix() {
#ifdef HAVE_LINGLONGAMG
    if (linglongamg_matrix) linglongamg_csr_destroy(linglongamg_matrix);
    linglongamg_matrix = nullptr;
#endif
#ifdef HAVE_XIANZHIKRYLOV
    if (xianzhikrylov_matrix) xianzhikrylov_matrix_destroy(xianzhikrylov_matrix);
    if (xianzhikrylov_rhs) xianzhikrylov_vector_destroy(xianzhikrylov_rhs);
    if (xianzhikrylov_solution) xianzhikrylov_vector_destroy(xianzhikrylov_solution);
    xianzhikrylov_matrix = nullptr; xianzhikrylov_rhs = nullptr; xianzhikrylov_solution = nullptr;
#endif
    for (void *buffer : {static_cast<void *>(device_rows.data), static_cast<void *>(device_columns.data),
                        static_cast<void *>(device_values.data), static_cast<void *>(device_rhs.data),
                        static_cast<void *>(device_solution.data)}) if (buffer) cudaFree(buffer);
    device_rows.data = device_columns.data = nullptr;
    device_values.data = device_rhs.data = device_solution.data = nullptr;
  }
};
std::map<std::intptr_t, std::unique_ptr<Session>> sessions;
std::mutex sessions_mutex;

std::string read_configuration(const char *path) {
  if (!path || !*path) throw std::runtime_error("Missing solver configuration file");
  std::ifstream stream(path, std::ios::binary);
  if (!stream) throw std::runtime_error(std::string("Cannot read configuration: ") + path);
  return {std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
}
void create_backend(Session &session) {
  if (session.backend == ELMER_LINGLONGAMG) {
#ifdef HAVE_LINGLONGAMG
    check_linglongamg(linglongamg_create_from_config(&session.linglongamg_handle,
        session.configuration.c_str()), "create_from_config");
#else
    throw std::runtime_error("Elmer was built without LinglongAMG");
#endif
  } else {
#ifdef HAVE_XIANZHIKRYLOV
    check_xianzhikrylov(xianzhikrylov_create(session.device, &session.xianzhikrylov_handle), "create");
    check_xianzhikrylov(xianzhikrylov_config_set(session.xianzhikrylov_handle,
        XIANZHIKRYLOV_CONFIG_FILE, session.configuration.c_str()), "config_set");
#else
    throw std::runtime_error("Elmer was built without XianzhiKrylov");
#endif
  }
}

void create_structure(Session &session, int rows, int nonzeros, const int *row_offsets,
                      const int *column_indices) {
#ifdef HAVE_LINGLONGAMG
  if (session.linglongamg_handle)
    check_linglongamg(linglongamg_reset(session.linglongamg_handle), "reset");
#endif
  session.clear_matrix();
  session.rows = rows; session.nonzeros = nonzeros;
  session.original_rows.assign(row_offsets, row_offsets + rows + 1);
  session.original_columns.assign(column_indices, column_indices + nonzeros);
  session.row_offsets.resize(rows + 1); session.column_indices.resize(nonzeros);
  session.ordering.resize(nonzeros); session.values.clear();
  if (row_offsets[0] != 1 || row_offsets[rows] != nonzeros + 1)
    throw std::runtime_error("Expected one-based Elmer CSR row offsets");
  for (int row = 0; row <= rows; ++row) {
    if (row_offsets[row] < 1 || row_offsets[row] > nonzeros + 1 ||
        (row && row_offsets[row] < row_offsets[row-1]))
      throw std::runtime_error("Invalid Elmer CSR row offsets");
    session.row_offsets[row] = row_offsets[row] - 1;
  }
  for (int row = 0; row < rows; ++row) {
    const int begin = session.row_offsets[row], end = session.row_offsets[row+1];
    for (int entry = begin; entry < end; ++entry) session.ordering[entry] = entry;
    std::sort(session.ordering.begin() + begin, session.ordering.begin() + end,
        [&](int left, int right) { return column_indices[left] < column_indices[right]; });
    for (int entry = begin; entry < end; ++entry) {
      const int column = column_indices[session.ordering[entry]] - 1;
      if (column < 0 || column >= rows || (entry > begin && column == session.column_indices[entry-1]))
        throw std::runtime_error("Invalid or duplicate Elmer CSR column");
      session.column_indices[entry] = column;
    }
  }
  session.device_rows.allocate(static_cast<std::size_t>(rows) + 1);
  session.device_columns.allocate(nonzeros); session.device_values.allocate(nonzeros);
  session.device_rhs.allocate(rows); session.device_solution.allocate(rows);
  session.device_rows.upload(session.row_offsets.data(), session.row_offsets.size());
  session.device_columns.upload(session.column_indices.data(), session.column_indices.size());
  if (session.backend == ELMER_LINGLONGAMG) {
#ifdef HAVE_LINGLONGAMG
    check_linglongamg(linglongamg_read_csr(&session.linglongamg_matrix, rows, rows, nonzeros,
        session.device_rows.data, session.device_columns.data, session.device_values.data), "read_csr");
#endif
  } else {
#ifdef HAVE_XIANZHIKRYLOV
    xianzhikrylov_matrix_data_t matrix{};
    matrix.abi_version = XIANZHIKRYLOV_ABI_VERSION; matrix.struct_size = sizeof(matrix);
    matrix.format = XIANZHIKRYLOV_CSR; matrix.value_type = XIANZHIKRYLOV_FP64;
    matrix.index_type = XIANZHIKRYLOV_INDEX_I32; matrix.block_size = 1;
    matrix.block_layout = XIANZHIKRYLOV_BLOCK_ROW_MAJOR;
    matrix.memory_space = XIANZHIKRYLOV_DEVICE; matrix.device_id = session.device;
    matrix.rows = rows; matrix.columns = rows; matrix.entries = nonzeros;
    matrix.row_offsets = {session.device_rows.data, (static_cast<std::uint64_t>(rows)+1)*sizeof(int)};
    matrix.column_indices = {session.device_columns.data, static_cast<std::uint64_t>(nonzeros)*sizeof(int)};
    matrix.values = {session.device_values.data, static_cast<std::uint64_t>(nonzeros)*sizeof(double)};
    check_xianzhikrylov(xianzhikrylov_matrix_create(&session.xianzhikrylov_matrix, &matrix), "matrix_create");
    check_xianzhikrylov(xianzhikrylov_vector_create(&session.xianzhikrylov_rhs, rows,
        session.device_rhs.data, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE), "rhs_create");
    check_xianzhikrylov(xianzhikrylov_vector_create(&session.xianzhikrylov_solution, rows,
        session.device_solution.data, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE), "solution_create");
#endif
  }
}

long double verify(const Session &session, const double *rhs, const std::vector<double> &solution,
                   double relative_tolerance, double absolute_tolerance) {
  long double residual_norm = 0, rhs_norm = 0;
  for (int row = 0; row < session.rows; ++row) {
    long double product = 0;
    for (int entry = session.row_offsets[row]; entry < session.row_offsets[row+1]; ++entry)
      product += static_cast<long double>(session.values[entry]) * solution[session.column_indices[entry]];
    residual_norm = std::hypot(residual_norm, static_cast<long double>(rhs[row]) - product);
    rhs_norm = std::hypot(rhs_norm, static_cast<long double>(rhs[row]));
    if (!std::isfinite(solution[row])) throw std::runtime_error("Non-finite GPU solution");
  }
  const long double target = std::max(static_cast<long double>(absolute_tolerance),
      static_cast<long double>(relative_tolerance) * rhs_norm);
  if (!std::isfinite(residual_norm) || residual_norm > target) {
    std::ostringstream message;
    message << std::scientific << "Independent residual verification failed: residual="
            << residual_norm << " target=" << target;
    throw std::runtime_error(message.str());
  }
  return rhs_norm > 0 ? residual_norm / rhs_norm : residual_norm;
}
}

extern "C" int ElmerLinglongAMGXianzhiKrylovSolve(
    std::intptr_t solver_key,int backend,int device,int rows,int nonzeros,
    const int *row_offsets,const int *column_indices,const double *values,
    const double *rhs,double *solution,const char *configuration,
    double relative_tolerance,double absolute_tolerance) {
  std::lock_guard<std::mutex> lock(sessions_mutex);
  bool failure_solution_valid=false;
  try {
    ElmerCampaignBackend(backend_name(backend));
    ElmerCampaignPhase(1,1);
    if(rows<=0||rows==INT_MAX||nonzeros<=0||nonzeros==INT_MAX||!row_offsets||!column_indices||!values||!rhs||!solution||
        device<0||!std::isfinite(relative_tolerance)||relative_tolerance<=0||!std::isfinite(absolute_tolerance)||absolute_tolerance<0)
      throw std::runtime_error("Invalid dimensions, buffers, device, or tolerances");
    const auto contents=read_configuration(configuration);
    auto &pointer=sessions[solver_key];bool created=false;
    if(pointer&&(pointer->backend!=backend||pointer->device!=device||pointer->configuration!=configuration||pointer->configuration_contents!=contents))pointer.reset();
    check_cuda(cudaSetDevice(device),"Select GPU");
    if(!pointer){pointer=std::make_unique<Session>(backend,device);pointer->configuration=configuration;
      pointer->configuration_contents=contents;create_backend(*pointer);created=true;}
    check_cuda(cudaDeviceSynchronize(),"Synchronize create/config");
    ElmerCampaignPhase(1,0);
    auto &session=*pointer;
    ElmerCampaignPhase(2,1);
    const bool pattern_changed=session.rows!=rows||session.nonzeros!=nonzeros||
      !std::equal(session.original_rows.begin(),session.original_rows.end(),row_offsets)||
      !std::equal(session.original_columns.begin(),session.original_columns.end(),column_indices);
    if(pattern_changed)create_structure(session,rows,nonzeros,row_offsets,column_indices);
    auto &current_values=session.current_values_buffer;current_values.resize(nonzeros);
    for(int i=0;i<nonzeros;++i){current_values[i]=values[session.ordering[i]];
      if(!std::isfinite(current_values[i]))throw std::runtime_error("Non-finite coefficient");}
    for(int i=0;i<rows;++i)if(!std::isfinite(rhs[i])||!std::isfinite(solution[i]))throw std::runtime_error("Non-finite b/x0");
    const bool values_changed=session.values!=current_values;
    check_cuda(cudaDeviceSynchronize(),"Synchronize structure/conversion");
    ElmerCampaignPhase(2,0);
    ElmerCampaignReuse(created,backend==ELMER_XIANZHIKRYLOV?int(pattern_changed):-1,int(pattern_changed||values_changed));
#ifdef HAVE_XIANZHIKRYLOV
    if(backend==ELMER_XIANZHIKRYLOV)ElmerCampaignDeferStatistics(campaign_xianzhikrylov_info,session.xianzhikrylov_handle);
#endif
    ElmerCampaignPhase(3,1);
    if(values_changed){session.device_values.upload(current_values.data(),current_values.size());session.values=current_values;}
    session.device_rhs.upload(rhs,rows);
    if(backend==ELMER_LINGLONGAMG){
      check_cuda(cudaMemset(session.device_solution.data,0,rows*sizeof(double)),"Initialize LinglongAMG solution");
      ElmerCampaignBackendZeroX0(rows);
    }else{session.device_solution.upload(solution,rows);ElmerCampaignBackendX0(rows,solution);}
    check_cuda(cudaDeviceSynchronize(),"Synchronize host-to-device");
    ElmerCampaignPhase(3,0);
    if(backend==ELMER_LINGLONGAMG){
#ifdef HAVE_LINGLONGAMG
      if(pattern_changed||values_changed){
        ElmerCampaignPhase(5,1);
        if(!pattern_changed)check_linglongamg(linglongamg_reset(session.linglongamg_handle),"reset");
        check_linglongamg(linglongamg_setup(session.linglongamg_handle,session.linglongamg_matrix),"setup");
        check_cuda(cudaDeviceSynchronize(),"Synchronize LinglongAMG setup");
        ElmerCampaignPhase(5,0);++session.preparations;
      }
      linglongamg_vec_t b{rows,session.device_rhs.data},x{rows,session.device_solution.data};
      ElmerCampaignPhase(6,1);
      check_linglongamg(linglongamg_solve(session.linglongamg_handle,&b,&x),"solve");
      check_cuda(cudaDeviceSynchronize(),"Synchronize LinglongAMG solve");
      ElmerCampaignPhase(6,0);
      linglongamg_solve_info_t info{};
      ElmerCampaignPhase(8,1);
      check_linglongamg(linglongamg_get_solve_info(session.linglongamg_handle,&info),"get_solve_info");
      check_cuda(cudaDeviceSynchronize(),"Synchronize committed LinglongAMG result");
      ElmerCampaignPhase(8,0);failure_solution_valid=true;
      ElmerCampaignStatus(0,info.converged,info.iterations);
      ElmerCampaignLibraryResidual(info.initial_residual,info.final_residual,info.relative_residual);
      if(!info.converged)throw std::runtime_error("LinglongAMG did not converge");
#endif
    }else{
#ifdef HAVE_XIANZHIKRYLOV
      if(pattern_changed){
        ElmerCampaignPhase(4,1);
        check_xianzhikrylov(xianzhikrylov_execute(session.xianzhikrylov_handle,XIANZHIKRYLOV_PHASE_ANALYSIS,session.xianzhikrylov_matrix,nullptr,nullptr),"analysis");
        check_cuda(cudaDeviceSynchronize(),"Synchronize XianzhiKrylov analysis");ElmerCampaignPhase(4,0);
      }
      if(pattern_changed||values_changed){
        ElmerCampaignPhase(5,1);
        check_xianzhikrylov(xianzhikrylov_execute(session.xianzhikrylov_handle,XIANZHIKRYLOV_PHASE_NUMERIC_PREPARE,session.xianzhikrylov_matrix,nullptr,nullptr),"numeric_prepare");
        check_cuda(cudaDeviceSynchronize(),"Synchronize XianzhiKrylov numeric prepare");ElmerCampaignPhase(5,0);++session.preparations;
      }
      ElmerCampaignDeferStatistics(campaign_xianzhikrylov_info,session.xianzhikrylov_handle);
      ElmerCampaignPhase(6,1);
      const auto status=xianzhikrylov_execute(session.xianzhikrylov_handle,XIANZHIKRYLOV_PHASE_SOLVE,session.xianzhikrylov_matrix,session.xianzhikrylov_solution,session.xianzhikrylov_rhs);
      check_cuda(cudaDeviceSynchronize(),"Synchronize XianzhiKrylov solve");ElmerCampaignPhase(6,0);
      failure_solution_valid=status==XIANZHIKRYLOV_CONVERGED||status==XIANZHIKRYLOV_MAX_ITERATIONS||status==XIANZHIKRYLOV_BREAKDOWN||status==XIANZHIKRYLOV_RESIDUAL_MISMATCH||status==XIANZHIKRYLOV_STAGNATED;
      ElmerCampaignStatus(status,status==XIANZHIKRYLOV_CONVERGED,-1);
      check_xianzhikrylov(status,"solve",true);
#endif
    }
    ElmerCampaignPhase(7,1);
    auto &result=session.result_buffer;result.resize(rows);
    check_cuda(cudaMemcpy(result.data(),session.device_solution.data,rows*sizeof(double),cudaMemcpyDeviceToHost),"Download result");
    std::copy(result.begin(),result.end(),solution);
    check_cuda(cudaDeviceSynchronize(),"Synchronize return");
    ElmerCampaignPhase(7,0);
    if(pattern_changed)++session.structures;++session.solves;
    return 0;
  }catch(const std::exception &error){
    ElmerCampaignError(error.what());
    auto it=sessions.find(solver_key);
    bool saved=false;
    if(failure_solution_valid&&it!=sessions.end()&&it->second&&it->second->device_solution.data){
      std::vector<double>last(rows);
      if(cudaMemcpy(last.data(),it->second->device_solution.data,rows*sizeof(double),cudaMemcpyDeviceToHost)==cudaSuccess){
        ElmerCampaignScaledFailureResult(last.data());saved=true;
      }
    }
    if(!saved)ElmerCampaignLinearFailure();
    std::cerr<<"ElmerLinglongAMGXianzhiKrylov: "<<error.what()<<std::endl;
    sessions.erase(solver_key);return 1;
  }
}
extern "C" void ElmerLinglongAMGXianzhiKrylovFinalize() {
  std::lock_guard<std::mutex> lock(sessions_mutex);
  sessions.clear();
}
