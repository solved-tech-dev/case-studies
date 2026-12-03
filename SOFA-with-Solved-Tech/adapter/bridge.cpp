#include "gpu_backend.inc"
constexpr int host_threads = 40;
// Set the host team size at each API entry. Restore the application setting on return.
struct HostThreads {
    const int previous=omp_get_max_threads();
    HostThreads() { omp_set_num_threads(host_threads); }
    ~HostThreads() { omp_set_num_threads(previous); }
};
struct System {
    std::vector<int64_t> row;
    std::vector<int> col;
    std::vector<double> a;
    std::unique_ptr<Context> ctx;
};
extern "C" void* campaign_direct_create(void* previous,int n,int nz,const int* rp,const int* ci,const double* a,const char*) {
    std::unique_ptr<System> s(static_cast<System*>(previous));
    HostThreads threads;
    try {
        require(n>0 && nz>0 && rp[n]==nz && omp_get_max_threads()==host_threads,"SOFA dimensions or host threads");
        bool same_pattern = s && s->row.size()==size_t(n)+1 && s->col.size()==size_t(nz)
             && std::equal(s->row.begin(),s->row.end(),rp)
             && std::equal(s->col.begin(),s->col.end(),ci);
        bool same_matrix = same_pattern && std::equal(s->a.begin(),s->a.end(),a);
        if (!same_pattern) {
            s.reset(new System);
            s->row.assign(rp,rp+n+1);s->col.assign(ci,ci+nz);
            s->ctx=create_context(n,s->row,ci,a);
        }
        if (!same_matrix) {
            s->a.assign(a,a+nz);
            factor(*s->ctx,!same_pattern,a);
        }
        return s.release();
    } catch(const std::exception &e) {std::fprintf(stderr,"SOFA_BRIDGE_ERROR %s\n",e.what());return nullptr;}
}
extern "C" int campaign_direct_solve(void* raw,const double* b,double* x) {
    HostThreads threads;
    try {
        auto& s=*static_cast<System*>(raw);
        int n=int(s.row.size()-1);
        backsolve(*s.ctx, n, x, b);
        return 0;
    } catch(const std::exception &e) {std::fprintf(stderr,"SOFA_BRIDGE_ERROR %s\n",e.what());return 1;}
}
extern "C" void campaign_direct_destroy(void* raw) {delete static_cast<System*>(raw);}
