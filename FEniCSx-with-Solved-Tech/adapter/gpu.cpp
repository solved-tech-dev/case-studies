// DOLFINx FP64/I32 CSR bridge to XianzhiKrylov and LinglongAMG.
#include <iterator>
#include <chrono>
#include <stdexcept>
#include <cstdio>
#include <fstream>
#include <cstdlib>
#include <string>
#include <cuda_runtime_api.h>
#include <XianzhiKrylovAPI.h>
#include "pc.hh"

struct Row {
    double analysis, setup, solve;
    int it, route, fallback, converged, calls;
};
double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

static void ck(int s, const char *call) {
    if (s)
        throw std::runtime_error(std::string(call) + " status=" + std::to_string(s));
}
#define CHECK(f) ck((f), #f)
struct Resources {
    xianzhikrylov_handle_t h{};
    xianzhikrylov_matrix_t A{};
    xianzhikrylov_vector_t x{}, b{};
    void *p{};
    ~Resources() {
        if (h)
            xianzhikrylov_destroy(h);
        if (A)
            xianzhikrylov_matrix_destroy(A);
        if (x)
            xianzhikrylov_vector_destroy(x);
        if (b)
            xianzhikrylov_vector_destroy(b);
        if (p)
            cudaFree(p);
    }
};
extern "C" int gpu_solve(int n, int nz, int *ia, int *ja, double *a, double *b, double *x,
                         Row *out, const char *config) try {
    // 每个线性系统独立创建句柄，每次重新构建 AMG 层次。

    PC pc;
    Resources r;
    cudaDeviceProp prop{};
    CHECK(cudaGetDeviceProperties(&prop, 0));
    if (std::string(prop.name).find("A100") == std::string::npos)
        throw std::runtime_error("Expected an A100 as CUDA device 0");
    CHECK(xianzhikrylov_create(0, &r.h));
    // The external preconditioner API preserves the original Krylov method.
    CHECK(xianzhikrylov_config_set(r.h, XIANZHIKRYLOV_CONFIG_JSON, config));
    // CSR、右端项和初值在计时前一次传到设备。两个库共享设备端的矩阵数组。
    {
        static const std::string lljson = [] {
            const char *path = std::getenv("LL_CFG");
            if (!path)
                throw std::runtime_error("LL_CFG is not set");
            std::ifstream f(path);
            if (!f)
                throw std::runtime_error("missing LinglongAMG config");
            return std::string(std::istreambuf_iterator<char>(f), {});
        }();
        CHECK(linglongamg_create_from_json_string(&pc.ll, lljson.c_str()));

        // 先知控制 FGMRES 迭代，下面的回调负责构造和使用玲珑 AMG。
        xianzhikrylov_preconditioner_desc_t desc{};
        desc.abi_version = XIANZHIKRYLOV_PRECONDITIONER_ABI_VERSION;
        desc.struct_size = sizeof desc;
        desc.flags = XIANZHIKRYLOV_PC_FIXED_LINEAR;
        desc.context = &pc;
        desc.prepare = PC::prepare;
        desc.apply = PC::apply;
        CHECK(xianzhikrylov_set_preconditioner(r.h, &desc));
    }
    CHECK(cudaMalloc(&r.p, 8ull * (nz + 2 * n) + 4ull * (n + 1 + nz)));
    double *da = (double *)r.p, *db = da + nz, *dx = db + n;
    int *di = (int *)(dx + n), *dj = di + n + 1;
    CHECK(cudaMemcpy(da, a, 8ull * nz, cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(db, b, 8ull * n, cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(dx, x, 8ull * n, cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(di, ia, 4ull * (n + 1), cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(dj, ja, 4ull * nz, cudaMemcpyHostToDevice));
    xianzhikrylov_matrix_data_t d{};
    d.abi_version = XIANZHIKRYLOV_ABI_VERSION;
    d.struct_size = sizeof d;
    d.format = XIANZHIKRYLOV_CSR;
    d.value_type = XIANZHIKRYLOV_FP64;
    d.index_type = XIANZHIKRYLOV_INDEX_I32;
    d.block_size = 1;
    d.block_layout = XIANZHIKRYLOV_BLOCK_ROW_MAJOR;
    d.memory_space = XIANZHIKRYLOV_DEVICE;
    d.rows = d.columns = n;
    d.entries = nz;
    d.row_offsets = {di, 4ull * (n + 1)};
    d.column_indices = {dj, 4ull * nz};
    d.values = {da, 8ull * nz};

    CHECK(linglongamg_read_csr(&pc.csr, n, n, nz, di, dj, da));
    CHECK(xianzhikrylov_matrix_create(&r.A, &d));
    CHECK(xianzhikrylov_vector_create(&r.x, n, dx, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE));
    CHECK(xianzhikrylov_vector_create(&r.b, n, db, XIANZHIKRYLOV_FP64, XIANZHIKRYLOV_DEVICE));
    CHECK(cudaDeviceSynchronize());

    // 构造时间包含结构分析和数值准备。同步后读墙钟，等待前一段 GPU 工作全部结束。
    auto t = now();
    CHECK(xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_ANALYSIS, r.A, nullptr, nullptr));
    CHECK(cudaDeviceSynchronize());
    out->analysis = now() - t;
    t = now();
    CHECK(
        xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_NUMERIC_PREPARE, r.A, nullptr, nullptr));
    CHECK(cudaDeviceSynchronize());
    out->setup = now() - t;

    // 求解时间包含迭代内的所有预条件应用。
    t = now();
    int status = xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_SOLVE, r.A, r.x, r.b);
    CHECK(cudaDeviceSynchronize());
    out->solve = now() - t;

    // 查询状态、回传解以及在 CPU 端重算真实残差均在计时外。
    xianzhikrylov_solve_info_t info{};
    info.abi_version = XIANZHIKRYLOV_SOLVE_INFO_ABI_VERSION;
    info.struct_size = sizeof(info);
    CHECK(xianzhikrylov_get_solve_info(r.h, &info));
    if (pc.setup != 1 || info.iterations != pc.calls)
        throw std::runtime_error("missing external AMG calls");
    out->calls = pc.calls;
    out->it = info.iterations;
    out->route = info.final_route_id;
    out->fallback = info.fallback_count;
    CHECK(cudaMemcpy(x, dx, 8ull * n, cudaMemcpyDeviceToHost));
    if (info.effective_precision || info.fallback_count)
        throw std::runtime_error("unexpected GPU precision/route fallback");
    out->converged = info.converged;
    return status;
} catch (const std::exception &e) {
    fprintf(stderr, "XianzhiKrylov bridge: %s\n", e.what());
    return -1;
}
