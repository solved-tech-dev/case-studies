#include "XianzhiKrylov_CprPressurePlugin.h"

#include <cuda_runtime.h>
#include <dlfcn.h>
#include <linglongamg.h>

#include <chrono>
#include <climits>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <memory>
#include <new>
#include <vector>
#include <fstream>
#include <algorithm>
#include <string>

namespace {

// Each BSR row contributes one count. Scan the counts in place with a
// recursively scanned array of block totals.
__global__ void scan_pressure_blocks(int* values, int count, int* totals)
{
    __shared__ int block[256];
    const int local = threadIdx.x;
    const int index = blockIdx.x * blockDim.x + local;
    block[local] = index < count ? values[index] : 0;
    __syncthreads();
    for (int stride = 1; stride < blockDim.x; stride *= 2) {
        const int increment = local >= stride ? block[local - stride] : 0;
        __syncthreads();
        block[local] += increment;
        __syncthreads();
    }
    if (index < count) values[index] = block[local];
    if (local == blockDim.x - 1) totals[blockIdx.x] = block[local];
}

__global__ void add_block_offsets(int* values, int count, const int* totals)
{
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (blockIdx.x && index < count) values[index] += totals[blockIdx.x - 1];
}

void scan_pressure_rows(int* values, int count, int* scratch)
{
    const int blocks = (count - 1) / 256 + 1;
    scan_pressure_blocks<<<blocks, 256>>>(values, count, scratch);
    if (blocks > 1) {
        scan_pressure_rows(scratch, blocks, scratch + blocks);
        add_block_offsets<<<blocks, 256>>>(values, count, scratch);
    }
}

__global__ void count_pressure(int rows, const uint64_t* rp, const uint64_t* ci,
                               const double* values, int* counts)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    int count = 0;
    for (uint64_t k = rp[row]; k < rp[row + 1]; ++k)
        count += ci[k] == row || fabs(values[9 * k]) > 1e-8;
    counts[row + 1] = count;
    if (row == 0) counts[0] = 0;
}

__global__ void extract_pressure(int rows, const uint64_t* rp, const uint64_t* ci,
                                 const double* values, const int* row_ptr,
                                 int* columns, double* pressure)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    int out = row_ptr[row];
    for (uint64_t k = rp[row]; k < rp[row + 1]; ++k) {
        const double value = values[9 * k];
        if (ci[k] == row || fabs(value) > 1e-8) {
            columns[out] = static_cast<int>(ci[k]);
            pressure[out++] = value;
        }
    }
}

__global__ void restrict_pressure(int rows, const double* residual, double* rhs)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows) rhs[row] = residual[3 * row];
}

__global__ void correct_residual(int rows, const uint64_t* rp, const uint64_t* ci,
                                 const double* values, const double* residual,
                                 const double* pressure, double* corrected)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    double r0 = residual[3 * row], r1 = residual[3 * row + 1], r2 = residual[3 * row + 2];
    // Prolongation has a single nonzero per block, so only read its first column.
    for (uint64_t k = rp[row]; k < rp[row + 1]; ++k) {
        const double p = pressure[ci[k]];
        r0 = fma(-values[9 * k], p, r0);
        r1 = fma(-values[9 * k + 3], p, r1);
        r2 = fma(-values[9 * k + 6], p, r2);
    }
    corrected[3 * row] = r0;
    corrected[3 * row + 1] = r1;
    corrected[3 * row + 2] = r2;
}

__global__ void add_pressure(int rows, const double* pressure, const double* ilu, double* output)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    output[3 * row] = ilu[3 * row] + pressure[row];
    output[3 * row + 1] = ilu[3 * row + 1];
    output[3 * row + 2] = ilu[3 * row + 2];
}

class PressureCycle {
public:
    ~PressureCycle()
    {
        Clock::time_point releaseStart;
        if (timing && prepared) {
            cudaStreamSynchronize(nullptr);
            releaseStart = Clock::now();
        }
        if (solver) destroy(solver);
        if (matrix) destroy_matrix(matrix);
        void* buffers[] = {row_ptr, columns, coefficients, rhs, pressure, corrected, correction, scan};
        for (void* buffer : buffers)
            if (buffer) cudaFree(buffer);
        if (library) dlclose(library);
        if (timing && prepared) {
            std::printf("OCP_CPR_TIMING backend=%s id=%u pressure_setup_s=%.9f pressure_apply_s=%.9f "
                        "pressure_release_s=%.9f pressure_calls=%u "
                        "amg_setup_s=%.9f amg_cycle_s=%.9f\n",
                        backend.c_str(), ordinal, prepareSeconds, applySeconds, elapsed(releaseStart), applications,
                        amgSetupSeconds, amgCycleSeconds);
        }
    }

    bool prepare(int n, uint64_t nnz, const uint64_t* rp, const uint64_t* ci,
                 const double* values, const char* config)
    {
        if (n < 1 || n >= INT_MAX || nnz == 0 || nnz > INT_MAX) return false;
        if (timing && cudaStreamSynchronize(nullptr) != cudaSuccess) return false;
        const auto start = timing ? Clock::now() : Clock::time_point{};
        rows = n;
        blocks = (rows - 1) / 256 + 1;
        rowOffsets = rp;
        columnIndices = ci;
        blockValues = values;
        if(const char* selected=std::getenv("OCP_CPR_AMG_BACKEND")) backend=selected;
        if(backend!="linglongamg") {
            std::fprintf(stderr,"Expected OCP_CPR_AMG_BACKEND=linglongamg\n");
            return false;
        }
        library = dlopen("liblinglongamg.so", RTLD_NOW | RTLD_LOCAL | RTLD_NODELETE);
        if (!library) {
            std::fprintf(stderr, "CPR: loading LinglongAMG failed: %s\n", dlerror());
            return false;
        }
        if (!symbol(create, "linglongamg_create_from_config") ||
            !symbol(read, "linglongamg_read_csr") || !symbol(setup, "linglongamg_setup") ||
            !symbol(cycle, "linglongamg_apply_cycle") || !symbol(destroy, "linglongamg_destroy") ||
            !symbol(destroy_matrix, "linglongamg_csr_destroy") ||
            !ok(create(&solver, config), "create"))
            return false;
        if (!allocate(row_ptr, size_t(rows) + 1) || !allocate(scan, size_t(rows) + 1) ||
            !allocate(columns, nnz) || !allocate(coefficients, nnz) ||
            !allocate(rhs, rows) || !allocate(pressure, rows) ||
            !allocate(corrected, size_t(rows) * 3) || !allocate(correction, size_t(rows) * 3))
            return false;
        count_pressure<<<blocks, 256>>>(rows, rp, ci, values, row_ptr);
        scan_pressure_rows(row_ptr, rows + 1, scan);
        int pressure_nnz = 0;
        if (cudaMemcpy(&pressure_nnz, row_ptr + rows, sizeof(pressure_nnz),
                       cudaMemcpyDeviceToHost) != cudaSuccess || pressure_nnz < rows)
            return false;
        extract_pressure<<<blocks, 256>>>(rows, rp, ci, values, row_ptr, columns, coefficients);
        if (cudaDeviceSynchronize() != cudaSuccess ||
            !ok(read(&matrix, rows, rows, pressure_nnz, row_ptr, columns, coefficients), "CSR"))
            return false;
        static bool audited = false;
        if (!audited && std::getenv("OCP_CPR_VALIDATE_HOST")) {
            std::vector<uint64_t> hrp(size_t(rows)+1), hci(nnz);
            std::vector<double> hval(nnz*9);
            std::vector<int> prp(size_t(rows)+1), pci(pressure_nnz);
            std::vector<double> pval(pressure_nnz);
            if (cudaMemcpy(hrp.data(),rp,hrp.size()*sizeof(uint64_t),cudaMemcpyDeviceToHost)!=cudaSuccess ||
                cudaMemcpy(hci.data(),ci,hci.size()*sizeof(uint64_t),cudaMemcpyDeviceToHost)!=cudaSuccess ||
                cudaMemcpy(hval.data(),values,hval.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
                cudaMemcpy(prp.data(),row_ptr,prp.size()*sizeof(int),cudaMemcpyDeviceToHost)!=cudaSuccess ||
                cudaMemcpy(pci.data(),columns,pci.size()*sizeof(int),cudaMemcpyDeviceToHost)!=cudaSuccess ||
                cudaMemcpy(pval.data(),coefficients,pval.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess) return false;
            size_t mismatch=0, out=0, zeros=0;
            for(int i=0;i<rows;++i) {
                mismatch += size_t(prp[i])!=out;
                for(uint64_t k=hrp[i];k<hrp[i+1];++k) {
                    const double value=hval[size_t(k)*9];
                    if(hci[k]==uint64_t(i) || std::abs(value)>1e-8) {
                        if(out>=pci.size()) return false;
                        mismatch += pci[out]!=int(hci[k]) || pval[out]!=value;
                        zeros += value==0.0;
                        ++out;
                    }
                }
            }
            mismatch += out!=size_t(pressure_nnz) || prp[rows]!=pressure_nnz;
            std::printf("OCP_CPR_PRESSURE_AUDIT rows=%d nnz=%d explicit_zeros=%zu mismatches=%zu threshold=1e-8\n",rows,pressure_nnz,zeros,mismatch);
            if(mismatch) return false;
            audited=true;
        }
        if (timing && cudaStreamSynchronize(nullptr) != cudaSuccess) return false;
        const auto setupStart = timing ? Clock::now() : Clock::time_point{};
        prepared = ok(setup(solver, matrix), "setup");
        if (timing && prepared) {
            prepared = cudaStreamSynchronize(nullptr) == cudaSuccess;
            const auto setupEnd = Clock::now();
            amgSetupSeconds = std::chrono::duration<double>(setupEnd - setupStart).count();
            prepareSeconds = std::chrono::duration<double>(setupEnd - start).count();
        }
        if (timing && prepared) {
            static unsigned serial=0;
            ordinal=++serial;
            std::printf("OCP_CPR_SETUP backend=%s id=%u rows=%d nnz=%d pressure_prepare_s=%.9f amg_setup_s=%.9f\n",backend.c_str(),ordinal,rows,pressure_nnz,prepareSeconds,amgSetupSeconds);
        }
        return prepared;
    }

    bool apply(const double* residual)
    {
        Clock::time_point start;
        if (timing) {
            // Complete the preceding Krylov work before charging time to AMG.
            if (cudaStreamSynchronize(nullptr) != cudaSuccess) return false;
            start = Clock::now();
        }
        restrict_pressure<<<blocks, 256>>>(rows, residual, rhs);
        linglongamg_vec_t source{rows, rhs};
        linglongamg_vec_t solution{rows, pressure};
        if (cudaGetLastError() != cudaSuccess) return false;
        if (timing && cudaStreamSynchronize(nullptr) != cudaSuccess) return false;
        const auto cycleStart = timing ? Clock::now() : Clock::time_point{};
        if (!ok(cycle(solver, &source, &solution), "apply_cycle")) return false;
        if (timing) {
            if (cudaStreamSynchronize(nullptr) != cudaSuccess) return false;
            const auto cycleEnd = Clock::now();
            amgCycleSeconds += std::chrono::duration<double>(cycleEnd - cycleStart).count();
            applySeconds += std::chrono::duration<double>(cycleEnd - start).count();
            ++applications;
        }
        correct_residual<<<blocks, 256>>>(rows, rowOffsets, columnIndices, blockValues,
                                           residual, pressure, corrected);
        if(cudaGetLastError()!=cudaSuccess) return false;
        static bool audited=false;
        if(!audited && std::getenv("OCP_CPR_VALIDATE_HOST")) {
            std::vector<uint64_t> hrp(size_t(rows)+1);
            if(cudaMemcpy(hrp.data(),rowOffsets,hrp.size()*sizeof(uint64_t),cudaMemcpyDeviceToHost)!=cudaSuccess) return false;
            std::vector<uint64_t> hci(hrp.back());
            std::vector<double> hval(size_t(hrp.back())*9),hp(rows),hb(rows),hr(size_t(rows)*3),hc(size_t(rows)*3);
            if(cudaMemcpy(hci.data(),columnIndices,hci.size()*sizeof(uint64_t),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hval.data(),blockValues,hval.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hp.data(),pressure,hp.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hb.data(),rhs,hb.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hr.data(),residual,hr.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hc.data(),corrected,hc.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess) return false;
            size_t mismatch=0; long double error2=0,scale2=0;
            for(int i=0;i<rows;++i) {
                mismatch+=hb[i]!=hr[size_t(i)*3];
                for(int j=0;j<3;++j) {
                    long double expected=hr[size_t(i)*3+j];
                    for(uint64_t k=hrp[i];k<hrp[i+1];++k)
                        expected-=static_cast<long double>(hval[size_t(k)*9+j*3])*hp[hci[k]];
                    const long double error=expected-hc[size_t(i)*3+j];
                    error2+=error*error;
                    scale2+=expected*expected+static_cast<long double>(hr[size_t(i)*3+j])*hr[size_t(i)*3+j];
                }
            }
            const long double relative=std::sqrt(error2/std::max(1e-300L,scale2));
            std::printf("OCP_CPR_RESIDUAL_AUDIT rows=%d restricted_rhs_mismatches=%zu correction_relative_error=%.12Le\n",rows,mismatch,relative);
            if(mismatch || !std::isfinite(relative) || relative>1e-12L) return false;
            audited=true;
        }
        return true;
    }

    bool combine(double* output)
    {
        add_pressure<<<blocks, 256>>>(rows, pressure, correction, output);
        if(cudaGetLastError()!=cudaSuccess) return false;
        static bool audited=false;
        if(!audited && std::getenv("OCP_CPR_VALIDATE_HOST")) {
            std::vector<double> hp(rows),hi(size_t(rows)*3),ho(size_t(rows)*3);
            if(cudaMemcpy(hp.data(),pressure,hp.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(hi.data(),correction,hi.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
               cudaMemcpy(ho.data(),output,ho.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess) return false;
            size_t mismatch=0; long double p2=0;
            for(int i=0;i<rows;++i) {
                p2+=static_cast<long double>(hp[i])*hp[i];
                mismatch+=ho[size_t(i)*3] != hi[size_t(i)*3]+hp[i];
                mismatch+=ho[size_t(i)*3+1] != hi[size_t(i)*3+1];
                mismatch+=ho[size_t(i)*3+2] != hi[size_t(i)*3+2];
            }
            std::printf("OCP_CPR_COMBINE_AUDIT rows=%d mismatches=%zu pressure_l2=%.12Le\n",rows,mismatch,std::sqrt(p2));
            if(mismatch || !std::isfinite(p2) || p2==0) return false;
            audited=true;
        }
        return true;
    }

    double* corrected{};
    double* correction{};

private:
    using Clock = std::chrono::steady_clock;

    static double elapsed(Clock::time_point start)
    {
        return std::chrono::duration<double>(Clock::now() - start).count();
    }

    const bool timing = std::getenv("OCP_CPR_TIMING") != nullptr;
    bool prepared{};
    double prepareSeconds{}, applySeconds{}, amgSetupSeconds{}, amgCycleSeconds{};
    unsigned applications{};

    template<class T> static bool allocate(T*& values, size_t count)
    {
        return cudaMalloc(&values, count * sizeof(T)) == cudaSuccess;
    }

    template<class T> bool symbol(T& function, const char* name)
    {
        function = reinterpret_cast<T>(dlsym(library, name));
        if (!function) std::fprintf(stderr, "CPR: missing LinglongAMG symbol %s\n", name);
        return function != nullptr;
    }

    static bool ok(linglongamg_status_t status, const char* stage)
    {
        if (status != LINGLONGAMG_STATUS_SUCCESS)
            std::fprintf(stderr, "CPR: LinglongAMG %s failed with status %d\n", stage, int(status));
        return status == LINGLONGAMG_STATUS_SUCCESS;
    }

    std::string backend="linglongamg";
    unsigned ordinal{};
    int rows{}, blocks{};
    const uint64_t *rowOffsets{}, *columnIndices{};
    const double* blockValues{};
    int *row_ptr{}, *columns{}, *scan{};
    double *coefficients{}, *rhs{}, *pressure{};
    void* library{};
    linglongamg_handle_t solver{};
    linglongamg_csr_t* matrix{};
    decltype(&linglongamg_create_from_config) create{};
    decltype(&linglongamg_read_csr) read{};
    decltype(&linglongamg_setup) setup{};
    decltype(&linglongamg_apply_cycle) cycle{};
    decltype(&linglongamg_destroy) destroy{};
    decltype(&linglongamg_csr_destroy) destroy_matrix{};
};

int create_pressure(int rows, uint64_t nnz, const uint64_t* row_ptr, const uint64_t* columns,
                    const double* values, const char* config, void** instance,
                    double** corrected_rhs, double** ilu_solution)
{
    try {
    std::unique_ptr<PressureCycle> pressure(new (std::nothrow) PressureCycle);
    if (!pressure || !pressure->prepare(rows, nnz, row_ptr, columns, values, config)) return 1;
    *corrected_rhs = pressure->corrected;
    *ilu_solution = pressure->correction;
    *instance = pressure.release();
    return 0;
    } catch(const std::exception& e){std::fprintf(stderr,"CPR prepare: %s\n",e.what());return 1;}
}

int apply_pressure(void* instance, const double* residual)
{
    try{return static_cast<PressureCycle*>(instance)->apply(residual) ? 0 : 1;}
    catch(const std::exception& e){std::fprintf(stderr,"CPR apply: %s\n",e.what());return 1;}
}

int combine_pressure(void* instance, double* output)
{
    return static_cast<PressureCycle*>(instance)->combine(output) ? 0 : 1;
}

void destroy_pressure(void* instance)
{
    delete static_cast<PressureCycle*>(instance);
}

} // namespace

extern "C" __attribute__((visibility("default")))
const XkCprPressurePluginV1* xk_cpr_pressure_plugin_v1()
{
    static const XkCprPressurePluginV1 api{create_pressure, apply_pressure, combine_pressure,
                                         destroy_pressure};
    return &api;
}
