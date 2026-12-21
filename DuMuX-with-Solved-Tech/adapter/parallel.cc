// DUNE-ISTL 2.10 distributed linear solver for the existing DuMuX model ABI.
#include <config.h>
#include <mpi.h>
#include <metis.h>
#include <sched.h>
#include <unistd.h>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>
#include <dune/common/parametertree.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/bvector.hh>
#include <dune/istl/owneroverlapcopy.hh>
#include <dune/istl/schwarz.hh>
#include <dune/istl/solvers.hh>
#include <dune/istl/paamg/amg.hh>
#include "measure.hh"
#include <HYPRE.h>
#include <HYPRE_parcsr_ls.h>
#include <_hypre_parcsr_ls.h>
#include "reuse.hh"
#include <algorithm>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <cstring>
#include <type_traits>

namespace {
using Block = Dune::FieldMatrix<double,1,1>;
using M = Dune::BCRSMatrix<Block>;
using V = Dune::BlockVector<Dune::FieldVector<double,1>>;
using Comm = Dune::OwnerOverlapCopyCommunication<int>;
using Op = Dune::OverlappingSchwarzOperator<M,V,V,Comm>;
using SP = Dune::OverlappingSchwarzScalarProduct<V,Comm>;
using FGMRES = Dune::RestartedFlexibleGMResSolver<V>;
using Ints=std::vector<int>;
using Reals=std::vector<double>;
static_assert(std::is_same_v<idx_t,int>);


int rank=-1, procs=0;
constexpr int root=0;
#define WORLD MPI_COMM_WORLD
void require(bool ok, const char* why) {
    if(!ok) throw std::runtime_error(why);
}
[[noreturn]] void abortJob(const char* msg) {
    std::fprintf(stderr,"rank %d: %s\n",rank,msg);
    if(rank>=0) MPI_Abort(WORLD,97);
    std::abort();
}

struct Stats {
    int rank,pid,cpu,affinity,owned,ghosts,entries,levels,iterations,applies,converged;
    double setup,solve;
};
struct Header { int n,nz,dim; double tol; };
struct Partition {
    int n=0,nz=0,owned=0,nlocal=0;
    Ints lengths,roff,counts,zoff,order,perm,ia,ja;
    Ints gid,offset,column;
    Reals packedRhs,packedA,localRhs,localA;
    Comm comm{WORLD};
    M matrix;
    V x,b;
    static Ints prefix(const Ints& v){
        Ints a(v.size()+1);
        std::partial_sum(v.begin(),v.end(),a.begin()+1);
        return a;
    }
    // METIS partitions the unweighted sparsity graph once per independent run.
    void pack(int* ap,int* aj) {
        require(ap[0]==0 && ap[n]==nz,"invalid CSR pointers");
        ia.assign(ap,ap+n+1); ja.assign(aj,aj+nz);
        Ints ptr(n+1),edges,part(n);
        edges.reserve(nz);
        for(int i=0;i<n;++i){
            require(ap[i]<ap[i+1],"empty row");
            bool diag=false;
            for(int q=ap[i];q<ap[i+1];++q){
                int j=aj[q];
                require(j>=0 && j<n,"invalid column");
                if(i!=j) edges.push_back(j); else diag=true;
            }
            require(diag,"missing diagonal");
            ptr[i+1]=edges.size();
        }
        int constraints=1,cut=0,num=n,p=procs,options[METIS_NOPTIONS];
        METIS_SetDefaultOptions(options);
        options[METIS_OPTION_SEED]=1;
        options[METIS_OPTION_NUMBERING]=0;
        int code=METIS_PartGraphKway(&num,&constraints,ptr.data(),edges.data(),nullptr,nullptr,nullptr,&p,
                                      nullptr,nullptr,options,&cut,part.data());
        require(code==METIS_OK,"METIS partition failed");
        for(int i=0;i<n;++i){
            int dest=part[i];
            require(dest>=0 && dest<procs,"partition id out of range");
            ++lengths[dest]; counts[dest]+=ap[i+1]-ap[i];
        }
        roff=prefix(lengths); zoff=prefix(counts);
        Ints pos=roff; order.resize(n);
        for(int i=0;i<n;++i) order[pos[part[i]]++]=i;
        perm.reserve(nz); packedRhs.resize(n); packedA.resize(nz);
        for(int i:order)for(int q=ap[i];q<ap[i+1];++q)perm.push_back(q);
        require(int(perm.size())==nz && roff.back()==n,"incomplete partition");
    }
    void create(Header h,int* ap,int* aj) {
        n=h.n;nz=h.nz;
        lengths.assign(procs,0);counts.assign(procs,0);
        if(rank==root)pack(ap,aj);
        MPI_Bcast(lengths.data(),procs,MPI_INT,root,WORLD);
        MPI_Bcast(counts.data(),procs,MPI_INT,root,WORLD);
        roff=prefix(lengths);zoff=prefix(counts);
        owned=lengths[rank];
        require(owned>0 && roff.back()==n && zoff.back()==nz,"invalid distribution");
        gid.resize(owned);
        MPI_Scatterv(order.data(),lengths.data(),roff.data(),MPI_INT,gid.data(),owned,MPI_INT,root,WORLD);
        Ints sizes,cols,localSize(owned);
        if(rank==root) {
            sizes.reserve(n);cols.reserve(nz);
            for(int i:order)sizes.push_back(ap[i+1]-ap[i]);
            for(int q:perm)cols.push_back(aj[q]);
        }
        MPI_Scatterv(sizes.data(),lengths.data(),roff.data(),MPI_INT,localSize.data(),owned,MPI_INT,root,WORLD);
        offset=prefix(localSize);
        column.resize(counts[rank]);
        MPI_Scatterv(cols.data(),counts.data(),zoff.data(),MPI_INT,column.data(),counts[rank],MPI_INT,root,WORLD);
        Ints local(n,-1),halo;
        for(int i=0;i<owned;++i)local[gid[i]]=i;
        for(int j:column)if(local[j]<0)halo.push_back(j);
        std::sort(halo.begin(),halo.end()); halo.erase(std::unique(halo.begin(),halo.end()),halo.end());
        gid.insert(gid.end(),halo.begin(),halo.end()); nlocal=gid.size();
        for(int i=owned;i<nlocal;++i)local[gid[i]]=i;
        std::vector<Ints> mirror(halo.size());
        std::vector<std::pair<int,int>> shared;
        for(int i=0;i<owned;++i){
            bool boundary=false;
            for(int t=offset[i];t<offset[i+1];++t){
                int j=column[t]=local[column[t]];
                if(j>=owned){boundary=true;mirror[j-owned].push_back(i);}
            }
            if(boundary)shared.emplace_back(gid[i],i);
        }
        for(int i=owned;i<nlocal;++i)shared.emplace_back(gid[i],i);
        std::sort(shared.begin(),shared.end());
        using Attr=Dune::OwnerOverlapCopyAttributeSet;
        using LocalIndex=Dune::ParallelLocalIndex<Attr::AttributeSet>;
        auto& set=comm.indexSet();
        set.beginResize();
        for(auto [g,l]:shared)set.add(g,LocalIndex(l,l<owned?Attr::owner:Attr::copy,true));
        set.endResize();
        comm.remoteIndices().rebuild<false>();
        // Verify that the communication identifies every remote row correctly.
        V probe(nlocal);probe=0.;
        for(int i=0;i<owned;++i)probe[i][0]=gid[i]+1.;
        comm.copyOwnerToAll(probe,probe);
        for(int i=owned;i<nlocal;++i)require(probe[i][0]==gid[i]+1.,"ghost owner mismatch");
        // Keep every owned row exactly. Copy rows use the identity with zero reverse links,
        // matching the Dirichlet overlap used by the ISTL parallel AMG example.
        matrix.setSize(nlocal,nlocal); matrix.setBuildMode(M::random);
        for(int i=0;i<owned;++i)matrix.setrowsize(i,localSize[i]);
        for(int i=owned;i<nlocal;++i)matrix.setrowsize(i,1+mirror[i-owned].size());
        matrix.endrowsizes();
        for(int i=0;i<owned;++i)for(int q=offset[i];q<offset[i+1];++q)matrix.addindex(i,column[q]);
        for(int i=owned;i<nlocal;++i){
            for(int j:mirror[i-owned])matrix.addindex(i,j);
            matrix.addindex(i,i);
        }
        matrix.endindices();matrix=0.;
        for(int i=owned;i<nlocal;++i)matrix[i][i][0][0]=1.;
        b.resize(nlocal); x.resize(nlocal);localRhs.resize(owned);localA.resize(counts[rank]);
    }
    void fill(Header h,int* ap,int* aj,double* a,double* rhs) {
        require(n==h.n && nz==h.nz,"changed matrix size");
        if(rank==root){
            require(std::equal(ia.begin(),ia.end(),ap)&&std::equal(ja.begin(),ja.end(),aj),"CSR structure changed");
            for(int k=0;k<nz;++k)packedA[k]=a[perm[k]];
            for(int i=0;i<n;++i)packedRhs[i]=rhs[order[i]];
        }
        MPI_Scatterv(packedA.data(),counts.data(),zoff.data(),MPI_DOUBLE,localA.data(),counts[rank],MPI_DOUBLE,root,WORLD);
        MPI_Scatterv(packedRhs.data(),lengths.data(),roff.data(),MPI_DOUBLE,localRhs.data(),owned,MPI_DOUBLE,root,WORLD);
        x=0.;b=0.;
        for(int i=0;i<owned;++i){
            b[i][0]=localRhs[i];
            for(int q=offset[i];q<offset[i+1];++q)matrix[i][column[q]][0][0]=localA[q];
        }
    }
    void gather(double* out){
        for(int i=0;i<owned;++i)localRhs[i]=x[i][0];
        MPI_Gatherv(localRhs.data(),owned,MPI_DOUBLE,packedRhs.data(),lengths.data(),roff.data(),MPI_DOUBLE,root,WORLD);
        if(rank==root)for(int i=0;i<n;++i)out[order[i]]=packedRhs[i];
    }
};

#include "pmis.hh"
struct Session {
    Partition p;
    std::shared_ptr<Op> op;
    std::unique_ptr<CountAMG> hierarchy;
    bench::ReuseAudit changes;
    std::ostringstream audit;
    int systems=0;
    std::string version;
    void solve(Header h, int* ap=nullptr, int* aj=nullptr,double* a=nullptr,double* rhs=nullptr,
               double* out=nullptr,bench::Row* result=nullptr){
        ++systems;
        MPI_Barrier(WORLD);
        auto t=MPI_Wtime();
        if(systems==1)p.create(h,ap,aj);
        p.fill(h,ap,aj,a,rhs);
        int action=rank==root ? int(changes.inspect(h.n,h.nz,ap,aj,a)) : 0;
        MPI_Bcast(&action,1,MPI_INT,root,WORLD);
        if(!op)op=std::make_shared<Op>(p.matrix,p.comm);
        SP dot(p.comm);
        double packTime=MPI_Wtime()-t;
        cpu_set_t affinity; CPU_ZERO(&affinity);
        require(sched_getaffinity(0,sizeof(affinity),&affinity)==0,"sched_getaffinity failed");
        Stats s{};s.rank=rank;s.pid=getpid();s.cpu=sched_getcpu();s.affinity=CPU_COUNT(&affinity);
        s.owned=p.owned;s.ghosts=p.nlocal-p.owned;s.entries=p.counts[rank];
        // Each phase starts at a barrier; reductions for reporting occur afterwards.
        MPI_Barrier(WORLD); t=MPI_Wtime();
        int builds=0,updates=0;
        if (action==bench::Build) {
            hierarchy=std::make_unique<CountAMG>(p);
            ++builds;
        } else if (action==bench::Update) {
            // The fine matrix is filled in place. Reuse interpolation and refresh
            // all coarse Galerkin operators, with fixed partitions.
            hierarchy->recalculateHierarchy();
            ++updates;
        }
        s.setup=action==bench::Reuse ? 0.0 : MPI_Wtime()-t;
        auto& amg=*hierarchy;
        amg.calls=0;
        s.levels=amg.levels();
        require(amg.category()==Dune::SolverCategory::overlapping,"AMG is not parallel");
        FGMRES solver(*op,dot,amg,h.tol,30,250,0);
        require(solver.category()==Dune::SolverCategory::overlapping,"FGMRES is not parallel");
        Dune::InverseOperatorResult r;
        MPI_Barrier(WORLD); t=MPI_Wtime();
        solver.apply(p.x,p.b,r);
        s.solve=MPI_Wtime()-t;
        s.iterations=r.iterations;s.applies=amg.calls;s.converged=r.converged;
        require(sched_getcpu()==s.cpu || s.affinity!=1,"process migrated");
        MPI_Barrier(WORLD); t=MPI_Wtime();
        p.gather(out);
        double transfer[]={packTime,MPI_Wtime()-t},overhead[2]{};
        MPI_Reduce(transfer,overhead,2,MPI_DOUBLE,MPI_MAX,root,WORLD);
        std::vector<Stats> all(procs);
        MPI_Gather(&s,sizeof(s),MPI_BYTE,all.data(),sizeof(s),MPI_BYTE,root,WORLD);
        if(rank==root){
            double setup=0,solve=0;int rows=0,nnz=0;
            for(const auto& v:all){
                setup=std::max(setup,v.setup);solve=std::max(solve,v.solve);
                rows+=v.owned;nnz+=v.entries;
                require(v.iterations==s.iterations && v.applies==s.iterations && v.converged==s.converged,
                        "inconsistent FGMRES or AMG count");
                audit<<systems<<','<<v.rank<<','<<v.pid<<','<<v.cpu<<','<<v.affinity<<','<<v.owned<<','<<v.ghosts
                     <<','<<v.entries<<','<<v.levels<<','<<v.iterations<<','<<v.applies<<','<<v.converged
                     <<','<<v.setup<<','<<v.solve<<','<<overhead[0]<<','<<overhead[1]<<'\n';
            }
            require(rows==h.n && nnz==h.nz,"incorrect number of global rows or entries");
            changes.record(builds,updates,s.applies);
            result->analysis=0.;result->setup=setup;result->solve=solve;result->it=s.iterations;
            result->route=-2;result->fallback=0;result->calls=s.applies;
            result->status=r.converged?1:2;
        }
    }
};
Session* session=nullptr;
void start(bool model){
    int provided=-1;
    if(MPI_Init_thread(nullptr,nullptr,MPI_THREAD_FUNNELED,&provided)!=MPI_SUCCESS)abortJob("MPI init failed");
HYPRE_Init();
    MPI_Comm_rank(WORLD,&rank);MPI_Comm_size(WORLD,&procs);
    require((rank==0)==model,"launcher assigned wrong rank");
    require(procs==std::stoi(std::getenv("DMX_RANKS")) && procs>1,"wrong number of ranks");
    require(provided>=MPI_THREAD_FUNNELED,"insufficient threading support");
    Dune::MPIHelper::instance();
    session=new Session;
    if(rank==root){
        int size; char str[MPI_MAX_LIBRARY_VERSION_STRING];
        MPI_Get_library_version(str,&size);
        session->version=std::string(str,strnlen(str,size));
        session->audit<<std::setprecision(17)
            <<"system,rank,pid,cpu,affinity,owned_rows,ghost_rows,owned_entries,levels,iterations,amg_calls,converged,setup_s,solve_s,distribution_max_s,gather_max_s\n";
    }
}
void finish(){
    if(rank==root){
        Header stop{};
        MPI_Bcast(&stop,sizeof(stop),MPI_BYTE,root,WORLD);
        session->changes.dump();
        std::ofstream("ranks.csv")<<session->audit.str();
        std::ofstream("mpi.txt")<<session->version<<"\nranks="<<procs<<"\nsystems="<<session->systems<<"\n";
    }
    delete session;
    session=nullptr;
HYPRE_Finalize();
    MPI_Finalize();
}
} // namespace
// Entry name fixed by the original model's generic CSR plugin ABI. No CUDA calls here.
extern "C" __attribute__((visibility("default"))) int gpu_solve(
    int n,int nz,int* ap,int* aj,double* a,double* rhs,double* out,bench::Row* result){
    try{
        if(!session){start(true);std::atexit(finish);}
        Header h{n,nz,std::stoi(std::getenv("DMX_DIM")),result->tol};
        require(h.tol==1e-6 && (h.dim==2 || h.dim==3),"invalid solver configuration");
        MPI_Bcast(&h,sizeof(h),MPI_BYTE,root,WORLD);
        session->solve(h,ap,aj,a,rhs,out,result);
        return result->status;
    }catch(const std::exception& e){abortJob(e.what());}catch(...){abortJob("unknown MPI root error");}
}
extern "C" __attribute__((visibility("default"))) int istl_worker(){
    try{
        start(false);
        for(;;){
            Header h{};
            MPI_Bcast(&h,sizeof(h),MPI_BYTE,root,WORLD);
            if(h.n==0)break;
            session->solve(h);
        }
        finish();return 0;
    }catch(const std::exception& e){abortJob(e.what());}catch(...){abortJob("unknown worker error");}
}
