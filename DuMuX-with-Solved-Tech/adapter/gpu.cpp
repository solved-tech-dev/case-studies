#include "measure.hh"
#include <cuda_runtime_api.h>
#include <XianzhiKrylovAPI.h>
#include <sstream>
#include "pc.hh"
using namespace bench;
static void ck(int s, const char *call)
{
    if (s)
        throw std::runtime_error(std::string(call) + " status=" + std::to_string(s));
}
#define CHECK(f) ck((f), #f)
struct Resources
{
    xianzhikrylov_handle_t h{};
    xianzhikrylov_matrix_t A{};
    xianzhikrylov_vector_t x{}, b{};
    xianzhikrylov_matrix_data_t data{};
    ~Resources()
    {
        if (h)
            xianzhikrylov_destroy(h);
        if (A)
            xianzhikrylov_matrix_destroy(A);
        if (x)
            xianzhikrylov_vector_destroy(x);
        if (b)
            xianzhikrylov_vector_destroy(b);

    }
};

// Destroy borrowed descriptors and solver handles before releasing device memory.
struct DeviceBuffer {
    void *p{};
    ~DeviceBuffer() { if (p) cudaFree(p); }
};
struct Session {
    DeviceBuffer buffer;
    PC pc;
    Resources r;
    ReuseAudit audit;
    ~Session() { audit.dump(); }
};
static Session *session=nullptr;
static void finish() { delete session; session=nullptr; }

extern "C" int gpu_solve(int n, int nz, int *ia, int *ja, double *a, double *b, double *x, Row *out)
{
    if (out->tol != 1e-6) throw std::runtime_error("unexpected FGMRES tolerance");
    if (!session) {
        cudaDeviceProp prop{};
        CHECK(cudaGetDeviceProperties(&prop,0));
        if (std::string(prop.name).find("A100") == std::string::npos)
            throw std::runtime_error("A100 required");
        session=new Session;
    }
    auto& pc=session->pc;
    auto& r=session->r;
    auto& audit=session->audit;
    const auto action=audit.inspect(n,nz,ia,ja,a);
    pc.begin(action);
    if (action == Build) {
        CHECK(xianzhikrylov_create(0,&r.h));
        std::ostringstream cfg;
        cfg << R"({"schema_version":2,"matrix_format":"csr","block_size":1,"solver":{"method":"fgmres","restart":30,"preconditioner":"external","initial_guess":"zero","max_iterations":250,"relative_tolerance":)"
            << out->tol << "}}";
        CHECK(xianzhikrylov_config_set(r.h,XIANZHIKRYLOV_CONFIG_JSON,cfg.str().c_str()));
        static const std::string lljson = []
        {
            std::ifstream f(getenv("LL_CFG"));
            if (!f)
                throw std::runtime_error("missing LinglongAMG config");
            return std::string(std::istreambuf_iterator<char>(f), {});
        }();
        CHECK(linglongamg_create_from_json_string(&pc.ll,lljson.c_str()));

        // 先知控制 FGMRES 迭代，下面的回调负责构造和使用玲珑 AMG。
        xianzhikrylov_preconditioner_desc_t desc{};
        desc.abi_version = XIANZHIKRYLOV_PRECONDITIONER_ABI_VERSION;
        desc.struct_size = sizeof desc;
        desc.flags = XIANZHIKRYLOV_PC_FIXED_LINEAR;
        desc.context = &pc;
        desc.prepare = PC::prepare;
        desc.apply = PC::apply;
        CHECK(xianzhikrylov_set_preconditioner(r.h,&desc));

        CHECK(cudaMalloc(&session->buffer.p,8ull*(nz+2*n)+4ull*(n+1+nz)));
    }
    // Arrays stay at the same addresses throughout this run. Each new RHS
    // and the zero initial guess are uploaded before starting the timers.
    double *da = static_cast<double *>(session->buffer.p), *db = da + nz, *dx = db + n;
    int *di = reinterpret_cast<int *>(dx+n), *dj = di + n + 1;
    if (action != Reuse)
        CHECK(cudaMemcpy(da,a,8ull*nz,cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(db,b,8ull*n,cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(dx,x,8ull*n,cudaMemcpyHostToDevice));
    if (action == Build) {
        CHECK(cudaMemcpy(di,ia,4ull*(n+1),cudaMemcpyHostToDevice));
        CHECK(cudaMemcpy(dj,ja,4ull*nz,cudaMemcpyHostToDevice));
        auto& d = r.data;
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
        CHECK(linglongamg_read_csr(&pc.csr,n,n,nz,di,dj,da));
        CHECK(xianzhikrylov_matrix_create(&r.A,&d));
        CHECK(xianzhikrylov_vector_create(&r.x,n,dx,XIANZHIKRYLOV_FP64,XIANZHIKRYLOV_DEVICE));
        CHECK(xianzhikrylov_vector_create(&r.b,n,db,XIANZHIKRYLOV_FP64,XIANZHIKRYLOV_DEVICE));
    }
    CHECK(cudaDeviceSynchronize());
    out->analysis = out->setup = 0.0;
    double t;
    if (action == Build) {
        t = now();
        CHECK(xianzhikrylov_execute(r.h,XIANZHIKRYLOV_PHASE_ANALYSIS,r.A,nullptr,nullptr));
        CHECK(cudaDeviceSynchronize());
        out->analysis = now() - t;
    }
    if (action != Reuse) {
        t = now();
        int rc=xianzhikrylov_execute(r.h,XIANZHIKRYLOV_PHASE_NUMERIC_PREPARE,r.A,nullptr,nullptr);
        CHECK(cudaDeviceSynchronize());
        out->setup = now() - t;
        if (rc || pc.last_status)
            throw std::runtime_error("NUMERIC_PREPARE status="+std::to_string(rc)
                +" LinglongAMG status="+std::to_string(pc.last_status));
    }

    // 求解时间包含迭代内的所有预条件应用。
    t = now();
    int status = xianzhikrylov_execute(r.h, XIANZHIKRYLOV_PHASE_SOLVE, r.A, r.x, r.b);
    CHECK(cudaDeviceSynchronize());
    out->solve = now() - t;

    // 查询状态、回传解以及在 CPU 端重算真实残差均在计时外。
    xianzhikrylov_solve_info_t info{};
    info.abi_version = XIANZHIKRYLOV_SOLVE_INFO_ABI_VERSION;
    info.struct_size = sizeof(info);
    CHECK(xianzhikrylov_get_solve_info(r.h,&info));
    out->it = info.iterations;
    out->route = info.final_route_id;
    out->fallback = info.fallback_count;
    CHECK(cudaMemcpy(x,dx,8ull*n,cudaMemcpyDeviceToHost));
    if (info.effective_precision || info.fallback_count)
        throw std::runtime_error("unexpected GPU precision/route fallback");
    if (info.iterations != pc.calls || info.final_route_id != 511)
        throw std::runtime_error("unexpected FGMRES route or missing AMG application");
    audit.record(pc.setup,pc.updates,pc.calls);
    out->calls = pc.calls;
    if (action==Build && std::atexit(finish)!=0)
        throw std::runtime_error("cannot register GPU finalization");
    return status;
}
