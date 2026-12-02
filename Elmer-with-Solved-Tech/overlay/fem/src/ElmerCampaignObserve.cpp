// Campaign observation only: in-memory validation, timing, separate post-test capture.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <openssl/evp.h>
#include "ElmerLinglongAMGXianzhiKrylov.h"
extern "C" {
void ElmerCampaignLinearBegin(uint64_t,int,int,const int*,const int*,const double*,const double*,const double*,const char*,const char*,const char*,int,double,double,int,int);
void ElmerCampaignLinearEnd(const double*);
void ElmerCampaignPermutation(int,int,const int*);
void ElmerCampaignScaling(int,double,double,int,const double*);
}
namespace {
using Clock=std::chrono::steady_clock;
namespace fs=std::filesystem;
double seconds(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
std::string quote(const std::string &s) {
  std::ostringstream out;out<<'"';
  for(unsigned char c:s) {
    if(c=='\\'||c=='"')out<<'\\'<<c;
    else if(c=='\n')out<<"\\n";
    else if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
    else out<<c;
  }out<<'"';return out.str();
}
fs::path root() {
  const char *p=std::getenv("ELMER_CAMPAIGN_DIR");
  if(!p||!*p)throw std::runtime_error("Missing ELMER_CAMPAIGN_DIR");
  return p;
}
bool flag(const char *name) {const char *p=std::getenv(name);return p&&std::string(p)=="1";}
bool validation() {return flag("ELMER_CAMPAIGN_VALIDATE");}
int calls=0;
bool capture() {
 const char *pick=std::getenv("ELMER_CAMPAIGN_CAPTURE_CALL");
 return flag("ELMER_CAMPAIGN_CAPTURE_SYSTEMS")&&(!pick||!*pick||std::atoi(pick)==calls);
}
bool retain() {return validation()||capture();}
template<class T>void dump(const fs::path &p,const T *data,std::size_t n) {
  if(fs::exists(p))throw std::runtime_error("Refusing overwrite: "+p.string());
  std::ofstream f(p,std::ios::binary);f.write(reinterpret_cast<const char*>(data),n*sizeof(T));
  if(!f)throw std::runtime_error("Cannot write: "+p.string());
  f.close();
  fs::permissions(p,fs::perms::owner_read|fs::perms::group_read|fs::perms::others_read);
}
struct Hash {
  EVP_MD_CTX *context=EVP_MD_CTX_new();
  Hash(){if(!context||EVP_DigestInit_ex(context,EVP_sha256(),nullptr)!=1)throw std::runtime_error("SHA256 init failed");}
  ~Hash(){EVP_MD_CTX_free(context);}
  void add(const void *p,std::size_t n){if(n&&EVP_DigestUpdate(context,p,n)!=1)throw std::runtime_error("SHA256 update failed");}
  std::string finish(){unsigned char b[EVP_MAX_MD_SIZE];unsigned n=0;
    if(EVP_DigestFinal_ex(context,b,&n)!=1)throw std::runtime_error("SHA256 finish failed");
    std::ostringstream s;for(unsigned i=0;i<n;++i)s<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b[i]);return s.str();}
};
template<class T>std::string sha(const T *p,std::size_t n){Hash h;h.add(p,n*sizeof(T));return h.finish();}
struct FrozenMatrix {
  std::vector<int>rows,cols;std::vector<double>values;
  std::string structure_sha,values_sha;fs::path last_export;
};
struct Record {
  std::uint64_t key=0;int call=0,solver_call=0,n=0,nnz=0,step=0,limit=-1,restart=-1;
  double time=0,tolerance=-1;std::string variable,method,prec,backend="ElmerNative",error;
  double library_initial=NAN,library_final=NAN,library_relative=NAN;
  Clock::time_point start;
  std::map<int,Clock::time_point>phase_start;std::map<int,double>phase_time;
  int status=-999,converged=-1,iterations=-1,created=-1,analysis=-1,numeric=0;
  std::shared_ptr<FrozenMatrix>original;std::vector<double>rhs,solution_scale;
  const double *live_x=nullptr;
  std::string b_sha,x0_sha,backend_x0_sha,variable_perm_sha,matrix_perm_sha;
  std::vector<double>memory_x0,memory_diag;
  std::vector<int>memory_variable_perm,memory_matrix_perm;
  double memory_rhs_scale=1;int memory_scale_method=0;
  fs::path snapshot;void(*statistics)(void*)=nullptr;void *statistics_context=nullptr;
};
std::vector<Record>stack;
std::map<std::uint64_t,int>solver_calls;
std::map<std::uint64_t,std::shared_ptr<FrozenMatrix>>frozen;
std::map<std::uint64_t,Clock::time_point>assembly_start;
std::map<std::uint64_t,double>assembly_accum;
std::map<int,Clock::time_point>global_start;
Clock::time_point pending_start;
bool has_pending_start=false;
Record &current(){if(stack.empty())throw std::runtime_error("No active linear record");return stack.back();}
void maps(int call){std::ifstream in("/proc/self/maps");std::ofstream out(root()/("loaded-maps-call-"+std::to_string(call)+".txt"));out<<in.rdbuf();}
void nullable(std::ostream &out,long double value){if(std::isfinite(value))out<<value;else out<<"null";}
void assembly_end(std::uint64_t key,int call) {
  auto it=assembly_start.find(key);if(it==assembly_start.end())return;
  const double t=assembly_accum[key]+seconds(it->second);
  std::ofstream out(root()/"assembly-timings.jsonl",std::ios::app);
  out<<std::setprecision(17)<<"{\"call\":"<<call<<",\"solver_key\":"<<key<<",\"assembly_and_boundary_wall_s\":"<<t
     <<",\"scope\":\"DefaultInitialize to SolveLinearSystem entry; excludes capture/linear solve\"}\n";
  assembly_start.erase(it);assembly_accum.erase(key);
}
void replay_memory_record(const Record&,long double);
void finish(const double *input_x,bool returned,bool scaled=false) {
  const double wall=seconds(current().start);
  auto r=std::move(current());stack.pop_back();
  std::vector<double>unscaled;
  const double *x=input_x;
  if(scaled&&x&&retain()) {
    if(r.solution_scale.size()!=static_cast<std::size_t>(r.n)) {
      r.error+="; missing coordinate transform for failed backend solution";x=nullptr;
    }else{
      unscaled.resize(r.n);
      for(int i=0;i<r.n;++i)unscaled[i]=x[i]*r.solution_scale[i];
      x=unscaled.data();
    }
  }
  long double rr=NAN,bb=NAN,maxr=NAN,xx=NAN;
  bool finite=false;
  if(retain()&&r.original&&x) {
    rr=bb=maxr=xx=0;finite=true;
    for(int i=0;i<r.n;++i) {
      if(!std::isfinite(x[i])||!std::isfinite(r.rhs[i])){finite=false;break;}
      long double ax=0;
      for(int k=r.original->rows[i]-1;k<r.original->rows[i+1]-1;++k)
        ax+=(long double)r.original->values[k]*x[r.original->cols[k]-1];
      const long double e=(long double)r.rhs[i]-ax;
      rr+=e*e;bb+=(long double)r.rhs[i]*r.rhs[i];xx+=(long double)x[i]*x[i];
      maxr=std::max(maxr,std::abs(e));
    }
    finite=finite&&std::isfinite(rr)&&std::isfinite(bb)&&std::isfinite(xx);
    if(!finite)rr=bb=maxr=xx=NAN;
  }
  fs::path solution_file;
  if(retain()&&x) {
    if(capture())solution_file=r.snapshot/(returned?"x.f64":"x_failed.f64");
    else {fs::create_directories(root()/"validation-solutions");solution_file=root()/"validation-solutions"/("call-"+std::to_string(r.call)+".f64");}
    dump(solution_file,x,r.n);
  }
  std::ofstream out(root()/"linear-timings.jsonl",std::ios::app);
  out<<std::setprecision(21)<<"{\"call\":"<<r.call<<",\"solver_call\":"<<r.solver_call<<",\"solver_key\":"<<r.key
     <<",\"variable\":"<<quote(r.variable)<<",\"time_step\":"<<r.step<<",\"simulation_time\":"<<r.time
     <<",\"backend\":"<<quote(r.backend)<<",\"method\":"<<quote(r.method)<<",\"preconditioner\":"<<quote(r.prec)
     <<",\"n\":"<<r.n<<",\"nnz\":"<<r.nnz<<",\"tolerance\":"<<r.tolerance<<",\"max_iterations\":"<<r.limit
     <<",\"restart\":";if(r.restart<0)out<<"null";else out<<r.restart;
  out<<",\"returned_normally\":"<<(returned?"true":"false")<<",\"full_linear_wall_s\":";
  if(returned)out<<wall;else out<<"null";
  out<<",\"linear_entry_to_failure_wall_s\":";if(returned)out<<"null";else out<<wall;
  out<<",\"status\":";if(r.status==-999)out<<"null";else out<<r.status;
  out<<",\"converged\":";if(r.converged<0)out<<"null";else out<<(r.converged?"true":"false");
  out<<",\"iterations\":";if(r.iterations<0)out<<"null";else out<<r.iterations;
  for(auto p:std::vector<std::pair<const char*,int>>{{"handle_created",r.created},{"analysis_performed",r.analysis},{"numeric_performed",r.numeric}}){
    out<<','<<quote(p.first)<<':';if(p.second<0)out<<"null";else out<<p.second;
  }
  const char *names[]={"","create_config_wall_s","conversion_allocation_pattern_upload_wall_s","h2d_wall_s","analysis_wall_s",
    "preconditioner_prepare_wall_s","solve_wall_s","d2h_wall_s","result_commit_query_wall_s"};
  for(int p=1;p<=8;++p){out<<','<<quote(names[p])<<':';if(r.phase_time.count(p))out<<r.phase_time[p];else out<<"null";}
  out<<",\"incomplete_phase_ids\":[";bool comma=false;
  for(auto p:r.phase_start){if(comma)out<<',';comma=true;out<<p.first;}
  out<<"],\"error\":"<<(r.error.empty()?"null":quote(r.error))<<",\"raw_verification_enabled\":"<<(retain()?"true":"false")
     <<",\"full_system_file_capture_enabled\":"<<(capture()?"true":"false")<<",\"raw_solution_finite\":";
  if(!retain()||!x)out<<"null";else out<<(finite?"true":"false");
  out<<",\"raw_residual_l2\":";nullable(out,std::sqrt(rr));
  out<<",\"raw_rhs_l2\":";nullable(out,std::sqrt(bb));
  out<<",\"raw_relative_residual_l2\":";nullable(out,bb>0?std::sqrt(rr/bb):NAN);
  out<<",\"raw_residual_max_abs\":";nullable(out,maxr);
  out<<",\"raw_solution_l2\":";nullable(out,std::sqrt(xx));
  out<<",\"library_initial_residual_l2\":";nullable(out,r.library_initial);
  out<<",\"library_final_residual_l2\":";nullable(out,r.library_final);
  out<<",\"library_relative_residual\":";nullable(out,r.library_relative);
  out<<",\"input_signatures\":";
  if(r.original)out<<"{\"native_structure_sha256\":"<<quote(r.original->structure_sha)<<",\"native_values_sha256\":"<<quote(r.original->values_sha)
    <<",\"b_sha256\":"<<quote(r.b_sha)<<",\"x0_sha256\":"<<quote(r.x0_sha)
    <<",\"variable_perm_sha256\":"<<quote(r.variable_perm_sha)<<",\"matrix_perm_sha256\":"<<quote(r.matrix_perm_sha)
    <<",\"backend_x0_sha256\":"<<quote(r.backend_x0_sha)<<'}';else out<<"null";
  out<<",\"snapshot\":"<<(r.snapshot.empty()?"null":quote(r.snapshot.string()))
     <<",\"validation_solution_file\":"<<(solution_file.empty()?"null":quote(solution_file.string()))<<"}\n";out.close();
  if(r.call==1||r.created==1)maps(r.call);
  if(r.statistics){std::cout<<"ELMER_CAMPAIGN_SDK_INFO_BEGIN call="<<r.call<<'\n';std::cout.flush();
    r.statistics(r.statistics_context);std::cout<<"ELMER_CAMPAIGN_SDK_INFO_END call="<<r.call<<'\n';std::cout.flush();}
  if(flag("A010_MEMORY_REPLAY")&&returned&&r.backend=="ElmerNative"&&r.solver_call==1)
    replay_memory_record(r,bb>0?std::sqrt(rr/bb):NAN);
}
}
extern "C" void ElmerCampaignAssemblyBegin(std::uint64_t key) {
  auto it=assembly_start.find(key);if(it!=assembly_start.end())assembly_accum[key]+=seconds(it->second);
  assembly_start[key]=Clock::now();
  static bool first=true;
  if(first){first=false;std::ofstream out(root()/"initialization-timing.json");
    out<<"{\"first_assembly_monotonic_ns\":"<<std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now().time_since_epoch()).count()
       <<",\"launcher_monotonic_ns\":"<<(std::getenv("ELMER_CAMPAIGN_LAUNCH_NS")?std::getenv("ELMER_CAMPAIGN_LAUNCH_NS"):"null")<<"}\n";}
}
extern "C" void ElmerCampaignStartClock(){pending_start=Clock::now();has_pending_start=true;}
extern "C" void ElmerCampaignGlobalPhase(int phase,int begin) {
  if(begin){global_start[phase]=Clock::now();return;}
  auto it=global_start.find(phase);
  if(it==global_start.end())throw std::runtime_error("Global phase end without begin");
  const double wall=seconds(it->second);global_start.erase(it);
  std::ofstream out(root()/"global-timings.jsonl",std::ios::app);
  out<<std::setprecision(17)<<"{\"phase\":"<<phase<<",\"wall_s\":"<<wall
     <<",\"scope\":"<<quote(phase==1?"LoadMesh2 entry to return, including mesh preparation":"StructuredMeshMapper entry to return")<<"}\n";
}
extern "C" void ElmerCampaignLinearBegin(std::uint64_t key,int n,int nnz,const int *rows,const int *cols,
 const double *values,const double *b,const double *x0,const char *var,const char *method,const char *prec,
 int step,double time,double tol,int limit,int restart) {
  const auto entry=has_pending_start?pending_start:Clock::now();has_pending_start=false;
  Record r;r.key=key;r.call=++calls;r.solver_call=++solver_calls[key];r.n=n;r.nnz=nnz;r.step=step;r.time=time;
  r.variable=var;r.method=method;r.prec=prec;r.tolerance=tol;r.limit=limit;r.restart=restart;r.live_x=x0;
  assembly_end(key,r.call);
  if(retain()) {
    auto previous=frozen[key];
    const bool same_structure=previous&&previous->rows.size()==std::size_t(n+1)&&previous->cols.size()==std::size_t(nnz)&&
      std::equal(previous->rows.begin(),previous->rows.end(),rows)&&std::equal(previous->cols.begin(),previous->cols.end(),cols);
    const bool same_values=same_structure&&std::memcmp(previous->values.data(),values,std::size_t(nnz)*sizeof(double))==0;
    if(same_values)r.original=previous;
    else {
      r.original=std::make_shared<FrozenMatrix>();auto &a=*r.original;
      a.rows.assign(rows,rows+n+1);a.cols.assign(cols,cols+nnz);a.values.assign(values,values+nnz);
      Hash h;h.add(&n,sizeof(n));h.add(&nnz,sizeof(nnz));h.add(rows,(n+1)*sizeof(int));h.add(cols,nnz*sizeof(int));
      a.structure_sha=h.finish();a.values_sha=sha(values,nnz);frozen[key]=r.original;
    }
    r.rhs.assign(b,b+n);r.b_sha=sha(b,n);r.x0_sha=sha(x0,n);r.solution_scale.assign(n,1.0);
    if(flag("A010_MEMORY_REPLAY"))r.memory_x0.assign(x0,x0+n);
    std::vector<int>lens(n);std::map<int,int>hist;std::uint64_t nonzero=0,nonfinite=0;
    for(int i=0;i<n;++i){lens[i]=rows[i+1]-rows[i];++hist[lens[i]];}
    for(int j=0;j<nnz;++j){nonzero+=values[j]!=0.0;nonfinite+=!std::isfinite(values[j]);}
    std::sort(lens.begin(),lens.end());
    std::ofstream st(root()/"matrix-stats.jsonl",std::ios::app);
    st<<std::setprecision(17)<<"{\"call\":"<<r.call<<",\"rows\":"<<n<<",\"stored_entries\":"<<nnz
      <<",\"numerically_nonzero\":"<<nonzero<<",\"explicit_zero_slots\":"<<nnz-nonzero<<",\"nonfinite\":"<<nonfinite
      <<",\"mean_stored_row_length\":"<<double(nnz)/n<<",\"min\":"<<lens.front()<<",\"p50\":"<<lens[(n-1)/2]
      <<",\"p95\":"<<lens[std::size_t(std::ceil(0.95*n))-1]<<",\"p99\":"<<lens[std::size_t(std::ceil(0.99*n))-1]
      <<",\"max\":"<<lens.back()<<",\"histogram\":{";
    bool sep=false;for(auto h:hist){if(sep)st<<',';sep=true;st<<quote(std::to_string(h.first))<<':'<<h.second;}st<<"}}\n";

    if(capture()) {
      r.snapshot=root()/"snapshots"/("call-"+std::to_string(r.call));
      if(!fs::create_directories(r.snapshot))throw std::runtime_error("Snapshot path exists");
      std::ofstream meta(r.snapshot/"matrix.meta");meta<<n<<' '<<nnz<<" 1\n";meta.close();
      bool linked_structure=false,linked_values=false;
      if(same_structure&&!previous->last_export.empty()){
        fs::create_hard_link(previous->last_export/"A.rows.i32",r.snapshot/"A.rows.i32");
        fs::create_hard_link(previous->last_export/"A.cols.i32",r.snapshot/"A.cols.i32");linked_structure=true;
      }else{dump(r.snapshot/"A.rows.i32",rows,n+1);dump(r.snapshot/"A.cols.i32",cols,nnz);}
      if(same_values&&!previous->last_export.empty()){fs::create_hard_link(previous->last_export/"A.values.f64",r.snapshot/"A.values.f64");linked_values=true;}
      else dump(r.snapshot/"A.values.f64",values,nnz);
      r.original->last_export=r.snapshot;dump(r.snapshot/"b.f64",b,n);dump(r.snapshot/"x0.f64",x0,n);
      std::ofstream metadata(r.snapshot/"metadata.json");
      metadata<<"{\"capture_location\":\"unscaled SolveLinearSystem entry after constraints/circuit collection\","
        "\"precision\":\"FP64\",\"native_format\":\"scalar_csr\",\"index_base\":1,\"index_bits\":32,\"call\":"<<r.call
        <<",\"solver_call\":"<<r.solver_call<<",\"variable\":"<<quote(r.variable)<<",\"time_step\":"<<step
        <<",\"rows\":"<<n<<",\"stored_entries\":"<<nnz<<",\"global_dof_order_signature\":null,"
        "\"same_A_structure_hardlinked\":"<<(linked_structure?"true":"false")<<",\"same_A_values_hardlinked\":"<<(linked_values?"true":"false")<<"}\n";
    }
  }
  r.start=retain()?Clock::now():entry;stack.push_back(std::move(r));
}
extern "C" void ElmerCampaignLinearEnd(const double *x){finish(x,true);}
extern "C" void ElmerCampaignLinearFailure(){finish(nullptr,false);}
extern "C" void ElmerCampaignAbortActive(const char *message){
  if(stack.empty())return;
  current().error=message?message:"native fatal numerical error";
  finish(current().live_x,false,true);
}
extern "C" void ElmerCampaignLayoutInt(const char *name,int n,const int *values){
  if(!capture())return;
  dump(current().snapshot/(std::string(name)+".i32"),values,n);
}
extern "C" void ElmerCampaignLayoutText(const char *text){
  if(!capture())return;
  std::ofstream out(current().snapshot/"circuit-layout.txt",std::ios::app);out<<text<<'\n';
}
extern "C" void ElmerCampaignScaledFailureResult(const double *x){finish(x,false,true);}
extern "C" void ElmerCampaignError(const char *error){current().error=error?error:"";}
extern "C" void ElmerCampaignBackend(const char *name){current().backend=name;}
extern "C" void ElmerCampaignStatus(int status,int converged,int iterations){auto &r=current();r.status=status;r.converged=converged;r.iterations=iterations;}
extern "C" void ElmerCampaignLibraryResidual(double initial,double final,double relative){
  auto&r=current();r.library_initial=initial;r.library_final=final;r.library_relative=relative;
}
extern "C" void ElmerCampaignReuse(int created,int analysis,int numeric){auto&r=current();r.created=created;r.analysis=analysis;r.numeric=numeric;}
extern "C" void ElmerCampaignDeferStatistics(void(*callback)(void*),void *context){auto&r=current();r.statistics=callback;r.statistics_context=context;}
extern "C" void ElmerCampaignBackendX0(int n,const double *x){
  if(!retain())return;
  auto&r=current();r.backend_x0_sha=sha(x,n);
  if(capture())dump(r.snapshot/"backend-x0.f64",x,n);
}
extern "C" void ElmerCampaignBackendZeroX0(int n){
  if(!retain())return;
  const std::vector<double>zeros(n,0);
  ElmerCampaignBackendX0(n,zeros.data());
}
extern "C" void ElmerCampaignPermutation(int kind,int n,const int *permutation) {
  if(!retain())return;
  auto&r=current();const auto h=sha(permutation,n);
  if(kind==1)r.variable_perm_sha=h;else r.matrix_perm_sha=h;
  if(flag("A010_MEMORY_REPLAY")){auto &v=kind==1?r.memory_variable_perm:r.memory_matrix_perm;v.assign(permutation,permutation+n);}
  if(capture()){const std::string name=kind==1?"variable-permutation":"matrix-permutation";dump(r.snapshot/(name+".i32"),permutation,n);
    std::ofstream out(r.snapshot/(name+".meta"));out<<n<<" int32 native_Elmer_mapping\n";}
}
extern "C" void ElmerCampaignScaling(int method,double rhs_scale,double average_scale,int n,const double *diag) {
  if(!retain())return;
  auto&r=current();
  if(flag("A010_MEMORY_REPLAY")){r.memory_scale_method=method;r.memory_rhs_scale=rhs_scale;if(method==1)r.memory_diag.assign(diag,diag+n);}
  if(method==1&&n!=r.n)throw std::runtime_error("Diagonal scaling size mismatch");
  if(method==1)for(int i=0;i<r.n;++i)r.solution_scale[i]=diag[i]*rhs_scale;
  else if(method==3)std::fill(r.solution_scale.begin(),r.solution_scale.end(),rhs_scale/average_scale);
  else if(method!=0&&method!=2)throw std::runtime_error("Unsupported Elmer scaling for failure snapshot");
  if(capture()){dump(r.snapshot/"backend-to-original-solution-scale.f64",r.solution_scale.data(),r.n);
    if(method==1)dump(r.snapshot/"diagonal-scaling.f64",diag,n);
    std::ofstream out(r.snapshot/"scaling.json");out<<std::setprecision(17)<<"{\"method\":"<<method<<",\"rhs_scale\":"<<rhs_scale<<",\"average_scale\":"<<average_scale
    <<",\"solution_relation\":\"x_original[i]=x_backend[i]*backend-to-original-solution-scale[i]\"}\n";}
}
extern "C" void ElmerCampaignPhase(int phase,int begin) {
  auto&r=current();
  if(begin){if(r.phase_start.count(phase))throw std::runtime_error("Nested phase ID");r.phase_start[phase]=Clock::now();}
  else{auto it=r.phase_start.find(phase);if(it==r.phase_start.end())throw std::runtime_error("Unstarted phase");
    r.phase_time[phase]+=seconds(it->second);r.phase_start.erase(it);}
}
extern "C" void ElmerCampaignField(const char *name,int n,const double *values,int np,const int *permutation,
    int dofs,int variable_type,int step,double time) {
  if(!retain())return;
  const std::string variable=name;
  const std::string id=sha(variable.data(),variable.size()).substr(0,20);
  const auto folder=root()/"fields"/("step-"+std::to_string(step));
  fs::create_directories(folder);
  const auto file=folder/(id+".f64");
  if(fs::exists(file))return;
  dump(file,values,n);
  fs::path permfile;
  if(np>0){permfile=folder/(id+".perm.i32");dump(permfile,permutation,np);}
  std::ofstream out(root()/"fields.jsonl",std::ios::app);
  out<<std::setprecision(17)<<"{\"variable\":"<<quote(variable)<<",\"time_step\":"<<step<<",\"simulation_time\":"<<time
     <<",\"values_count\":"<<n<<",\"dofs\":"<<dofs<<",\"variable_type\":"<<variable_type
     <<",\"values_file\":"<<quote(file.string())<<",\"permutation_count\":"<<np
     <<",\"permutation_file\":"<<(permfile.empty()?"null":quote(permfile.string()))<<"}\n";
}

extern "C" void ElmerCampaignNativePrepared(){++current().numeric;}

namespace {
void replay_memory_record(const Record&r,long double native_residual){
 if(!r.original||r.memory_scale_method!=1||r.memory_diag.size()!=std::size_t(r.n)||r.memory_x0.size()!=std::size_t(r.n))
   throw std::runtime_error("Incomplete original input/scaling for memory replay");
 const auto parent=root();const auto out=parent/"in-memory-replay";fs::create_directories(out);
 auto values=r.original->values;auto rhs=r.rhs;auto solution=r.memory_x0;
 long double aq2=0,ap2=0,aqmax=0;
 for(int i=0;i<r.n;++i){long double aq=0;for(int j=r.original->rows[i]-1;j<r.original->rows[i+1]-1;++j)if((r.original->cols[j]-1)%4==3){aq+=values[j];ap2+=(long double)values[j]*values[j];}aq2+=aq*aq;aqmax=std::max(aqmax,std::abs(aq));}
 const char *path=std::getenv("A010_REPLAY_CONFIG_FILE"),*tol_text=std::getenv("A010_REPLAY_GPU_TOL");
 if(!path||!tol_text)throw std::runtime_error("Missing memory replay configuration");
 const std::string config=path;const double tol=std::stod(tol_text);
 setenv("A010_MEMORY_REPLAY","0",1);setenv("ELMER_CAMPAIGN_DIR",out.c_str(),1);
 const std::uint64_t key=0x7fff0010;
 ElmerCampaignLinearBegin(key,r.n,r.nnz,r.original->rows.data(),r.original->cols.data(),values.data(),rhs.data(),solution.data(),"flow solution frozen same input replay","bicgstab","ilu0",r.step,r.time,tol,500,-1);
 if(!r.memory_variable_perm.empty())ElmerCampaignPermutation(1,r.memory_variable_perm.size(),r.memory_variable_perm.data());
 if(!r.memory_matrix_perm.empty())ElmerCampaignPermutation(2,r.memory_matrix_perm.size(),r.memory_matrix_perm.data());
 ElmerCampaignScaling(1,r.memory_rhs_scale,1,r.n,r.memory_diag.data());
 for(int i=0;i<r.n;++i){for(int j=r.original->rows[i]-1;j<r.original->rows[i+1]-1;++j)values[j]*=r.memory_diag[i]*r.memory_diag[r.original->cols[j]-1];rhs[i]=(rhs[i]*r.memory_diag[i])/r.memory_rhs_scale;solution[i]/=r.memory_diag[i]*r.memory_rhs_scale;}
 const int ret=ElmerLinglongAMGXianzhiKrylovSolve(key,2,0,r.n,r.nnz,r.original->rows.data(),r.original->cols.data(),values.data(),rhs.data(),solution.data(),config.c_str(),tol,0);
 if(ret==0){for(int i=0;i<r.n;++i)solution[i]=(solution[i]*r.memory_diag[i])*r.memory_rhs_scale;ElmerCampaignLinearEnd(solution.data());}
 setenv("ELMER_CAMPAIGN_DIR",parent.c_str(),1);setenv("A010_MEMORY_REPLAY","1",1);
 std::ofstream meta(out/"completed.json");
 meta<<std::setprecision(21)<<"{\"completed\":true,\"source_main_solver_call\":"<<r.solver_call<<",\"native_raw_relative_residual_l2\":"<<native_residual<<",\"gpu_tolerance\":"<<tol<<",\"pressure_constant_Aq_l2\":"<<std::sqrt(aq2)<<",\"pressure_constant_Aq_max\":"<<aqmax<<",\"pressure_columns_frobenius\":"<<std::sqrt(ap2)<<",\"pressure_block_normalized_action\":"<<std::sqrt(aq2/(ap2*(r.n/4)))<<",\"adapter_return\":"<<ret<<",\"full_system_files_written\":false,\"scope\":\"first actual coupled A,b,x0 retained in RAM; integrated application callback; ordinary SDK API; native result unchanged\"}\n";
}
}
