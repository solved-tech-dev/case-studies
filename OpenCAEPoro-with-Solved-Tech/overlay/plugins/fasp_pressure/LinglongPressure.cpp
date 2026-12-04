// Optional host FASPCPR -> device LinglongAMG pressure-cycle adapter.
// FASP retains full-system Krylov, restriction/prolongation and block ILU.
#include "LinglongPressure.h"
#include "linglongamg.h"
#include <cuda_runtime_api.h>
#include <dlfcn.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
namespace {
using Clock=std::chrono::steady_clock;
double seconds(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
void cuda_ok(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
void amg_ok(linglongamg_status_t e) { if(e!=LINGLONGAMG_STATUS_SUCCESS) throw std::runtime_error("LinglongAMG status="+std::to_string(int(e))); }
struct Pressure {
    void *library=nullptr;
    linglongamg_handle_t solver=nullptr;
    linglongamg_csr_t *matrix=nullptr;
    int *ia=nullptr,*ja=nullptr,n=0;
    double *values=nullptr,*rhs=nullptr,*solution=nullptr;
    unsigned calls=0;
    double setup_s=0,cycle_s=0,transfer_s=0;
    decltype(&linglongamg_create_from_config) create=nullptr;
    decltype(&linglongamg_read_csr) read=nullptr;
    decltype(&linglongamg_setup) setup=nullptr;
    decltype(&linglongamg_apply_cycle) cycle=nullptr;
    decltype(&linglongamg_destroy) destroy=nullptr;
    decltype(&linglongamg_csr_destroy) destroy_matrix=nullptr;
    template<class T> void symbol(T& f,const char* name) {
        f=reinterpret_cast<T>(dlsym(library,name));
        if(!f) throw std::runtime_error(std::string("Missing SDK symbol ")+name);
    }
    template<class T> void alloc(T*& p,size_t count) { cuda_ok(cudaMalloc(reinterpret_cast<void**>(&p),count*sizeof(T))); }
    ~Pressure() {
        if(solver && destroy) destroy(solver);
        if(matrix && destroy_matrix) destroy_matrix(matrix);
        void* buffers[]={ia,ja,values,rhs,solution};
        for(auto p:buffers) if(p) cudaFree(p);
        if(library) dlclose(library);
        if(n) std::printf("OCP_FASP_LINGLONG_API setup_s=%.9f cycle_s=%.9f transfer_s=%.9f calls=%u\n",setup_s,cycle_s,transfer_s,calls);
    }
    void prepare(int rows,int nnz,const int* row_ptr,const int* columns,const double* a) {
        n=rows;
        const char* config=std::getenv("OCP_FASP_LINGLONGAMG_CONFIG");
        if(!config || !*config) throw std::runtime_error("Set OCP_FASP_LINGLONGAMG_CONFIG");
        cuda_ok(cudaSetDevice(0));
        library=dlopen("liblinglongamg.so",RTLD_NOW|RTLD_LOCAL|RTLD_NODELETE);
        if(!library) throw std::runtime_error(dlerror());
        symbol(create,"linglongamg_create_from_config"); symbol(read,"linglongamg_read_csr");
        symbol(setup,"linglongamg_setup"); symbol(cycle,"linglongamg_apply_cycle");
        symbol(destroy,"linglongamg_destroy"); symbol(destroy_matrix,"linglongamg_csr_destroy");
        amg_ok(create(&solver,config));
        alloc(ia,size_t(n)+1); alloc(ja,nnz); alloc(values,nnz); alloc(rhs,n); alloc(solution,n);
        cuda_ok(cudaMemcpy(ia,row_ptr,(size_t(n)+1)*sizeof(int),cudaMemcpyHostToDevice));
        cuda_ok(cudaMemcpy(ja,columns,size_t(nnz)*sizeof(int),cudaMemcpyHostToDevice));
        cuda_ok(cudaMemcpy(values,a,size_t(nnz)*sizeof(double),cudaMemcpyHostToDevice));
        amg_ok(read(&matrix,n,n,nnz,ia,ja,values));
        cuda_ok(cudaDeviceSynchronize()); auto t=Clock::now();
        amg_ok(setup(solver,matrix)); cuda_ok(cudaDeviceSynchronize()); setup_s=seconds(t);
        std::printf("OCP_FASP_LINGLONG_PREPARED rows=%d nnz=%d api_setup_s=%.9f\n",n,nnz,setup_s);
    }
    void apply(const double* b,double* x) {
        auto transfer=Clock::now();
        cuda_ok(cudaMemcpy(rhs,b,size_t(n)*sizeof(double),cudaMemcpyHostToDevice));
        cuda_ok(cudaMemset(solution,0,size_t(n)*sizeof(double)));
        cuda_ok(cudaDeviceSynchronize()); transfer_s+=seconds(transfer);
        linglongamg_vec_t source{n,rhs},target{n,solution};
        auto t=Clock::now(); amg_ok(cycle(solver,&source,&target)); cuda_ok(cudaDeviceSynchronize()); cycle_s+=seconds(t);
        transfer=Clock::now(); cuda_ok(cudaMemcpy(x,solution,size_t(n)*sizeof(double),cudaMemcpyDeviceToHost)); transfer_s+=seconds(transfer);
        ++calls;
    }
};
std::unique_ptr<Pressure> pressure;
void fail(const char* stage,const std::exception& e) { std::fprintf(stderr,"FASP Linglong pressure %s failed: %s\n",stage,e.what()); std::fflush(nullptr); std::exit(78); }
}
extern "C" int ocp_fasp_linglong_enabled() {
    const char* name=std::getenv("OCP_FASP_PRESSURE_BACKEND");
    if(!name || !*name || std::strcmp(name,"fasp")==0) return 0;
    if(std::strcmp(name,"linglongamg")==0) return 1;
    std::fprintf(stderr,"OCP_FASP_PRESSURE_BACKEND must be fasp or linglongamg\n"); std::exit(78);
}
extern "C" void ocp_fasp_linglong_release() { pressure.reset(); }
extern "C" void ocp_fasp_linglong_setup(int n,int nnz,const int* ia,const int* ja,const double* a) {
    try { pressure.reset(new Pressure); pressure->prepare(n,nnz,ia,ja,a); }
    catch(const std::exception& e) { fail("setup",e); }
}
extern "C" void ocp_fasp_linglong_cycle(const double* b,double* x) {
    try { if(!pressure) throw std::runtime_error("Missing pressure hierarchy"); pressure->apply(b,x); }
    catch(const std::exception& e) { fail("cycle",e); }
}
