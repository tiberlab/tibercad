/*
 * This file is part of the tiberCAD module kpm.
 *
 * tiberCAD modules are licensed under the GNU General Public License v3.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published
 * by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file KpmTiming.cpp
 * \brief Profiling interfaces and aggregated KPM timing reports.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "KpmTiming.h"
#include "KpmScalarCpu.h"
#include "KpmSnapshot.h"
#include "KpmOpticalBatch.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <mutex>
#include <sstream>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__GNUC__) && defined(__linux__)
extern "C" int openblas_get_num_threads() __attribute__((weak));
extern "C" int mkl_get_max_threads() __attribute__((weak));
#endif
#ifdef KPM_WITH_CUDA
extern "C" int kpm_cuda_k_device_count();
extern "C" int kpm_cuda_k_prepare(int n,int nnz,int* rows,int* columns,void* values,
    std::int64_t seed,int lanczos,void** snapshot,char* error,int size);
extern "C" void kpm_cuda_k_destroy(void* snapshot);
extern "C" int kpm_cuda_k_calibrate(void* snapshot,int orders,double* costs,char* error,int size);
extern "C" int kpm_cuda_k_compute(void* snapshot,int orders,int probes,int projections,const std::int64_t* seeds,
    double* moments,int groups,const int* group,const void* phase,int orbitals,double trace,
    int period,const int* color,int block,int reuse,int bounded,double* center,double* width,
    double* timing,char* error,int size);
extern "C" int kpm_cuda_k_safe_scale(void* snapshot);
extern "C" void kpm_cuda_release_workspace();
extern "C" int kpm_cuda_set_worker_device(int);
extern "C" int kpm_cuda_device_identity(char*,int);
extern "C" void kpm_optical_cuda_release_workspace();
extern "C" double kpm_optical_cuda_memory_mb();
extern "C" int kpm_optical_cuda_begin(int,int,double);
extern "C" void kpm_optical_cuda_select(int,double);
extern "C" int kpm_optical_cuda_consumed();
extern "C" int kpm_optical_cuda_download(int,double*);
extern "C" void kpm_optical_cuda_end();
extern "C" int kpm_optical_cuda_stream(int,int,int,const kpm::OpticalBatchRecord*,double,
    const kpm::FastChebData*,double*,char*,int);
extern "C" int kpm_optical_cuda_batch_capacity(int,int,int,double,int,int);
extern "C" int kpm_optical_cuda_batch(int,int,int,int,int,const kpm::OpticalBatchRecord*,double,
    const kpm::FastChebData*,kpm::OpticalBatchConsumer,void*,char*,int);
extern "C" void kpm_optical_cuda_batch_release();
#endif
namespace {
// Provider assembly and compute-only CPU/GPU workers can overlap.
std::mutex profile_mutex;
std::array<double,kpm::PhaseCount> times{};
std::array<long long,kpm::CounterCount> counts{};
bool active=false;
long long cpu_pack_unavailable=0,cpu_pack_speed=0,cpu_pack_validation=0;
long long cpu_real_calls=0,cpu_pair_calls=0,cpu_kernel_fallbacks=0,cpu_wide_calls=0,cpu_quad_calls=0,cpu_classified_calls=0;
std::array<std::int64_t,4> cpu_coefficients{};
std::int64_t cpu_probe_requested=0,cpu_probe_unique=0,cpu_probe_batches=0;
double cpu_probe_scan=0;
std::int64_t cpu_factor_edges=0,cpu_factor_groups=0,cpu_factor_saved=0,cpu_factor_inspected=0,cpu_factor_selected=0;
std::int64_t cpu_tail_active=0,cpu_tail_padded=0,cpu_tail_selected=0,cpu_tail_bypassed=0;
std::int64_t cpu_factor_screened=0,cpu_factor_low_reuse=0,cpu_factor_screen_limit=0,cpu_plan_cache_hits=0;
std::int64_t cpu_sample_edges=0,cpu_sample_products=0,cpu_sample_saved=0;
double cpu_factor_setup=0,cpu_options_tuning=0;

std::string multi_gpu_reason;
std::vector<std::string> scalar_notes;
std::size_t omitted_scalar_notes=0;
std::vector<std::string> multi_gpu_notes;
std::vector<std::string> k_queue_summaries;
std::size_t omitted_multi_gpu_notes=0;
const char* blas_thread_api() {
#if defined(__GNUC__) && defined(__linux__)
  if(openblas_get_num_threads)return "OpenBLAS";
  if(mkl_get_max_threads)return "MKL";
#endif
  return "unknown";
}
std::string cpu_model() {
#ifdef __linux__
  std::ifstream input("/proc/cpuinfo");std::string line;
  while(std::getline(input,line)) {
    const auto colon=line.find(':');if(colon==std::string::npos)continue;
    const auto key=line.substr(0,colon);
    if(key.find("model name")==std::string::npos && key.find("Hardware")==std::string::npos)continue;
    const auto begin=line.find_first_not_of(" \t",colon+1);
    if(begin!=std::string::npos)return line.substr(begin);
  }
#endif
  return "unavailable";
}
int linked_blas_threads() {
#if defined(__GNUC__) && defined(__linux__)
  if(openblas_get_num_threads)return openblas_get_num_threads();
  if(mkl_get_max_threads)return mkl_get_max_threads();
#endif
  return 0;
}
}
extern "C" int kpm_reconstruct_jackson(int,const double*,double,double,int,const double*,double*,double*,int);
// Preserve the existing public numeric-core entry point.
extern "C" int kpm_reconstruct_dos(int orders,const double* moments,double center,double width,
    int count,const double* energies,double* dos,double* idos) {
  return kpm_reconstruct_jackson(orders,moments,center,width,count,energies,dos,idos,3);
}
// Do not put an OpenMP team around an already multithreaded BLAS.
// Unknown vendors retain their own thread policy.
extern "C" int kpm_blas_outer_threads() {
#ifdef _OPENMP
  if(linked_blas_threads()==1)return std::max(1,omp_get_max_threads());
#endif
  return 1;
}
extern "C" double kpm_optical_gpu_memory_mb() {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_memory_mb();
#else
  return 0;
#endif
}
extern "C" int kpm_optical_gpu_begin(int count,int mask,double workspace_mb) {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_begin(count,mask,workspace_mb);
#else
  (void)count;(void)mask;(void)workspace_mb;return 0;
#endif
}
extern "C" void kpm_optical_gpu_select(int kind,double factor) {
#ifdef KPM_WITH_CUDA
  kpm_optical_cuda_select(kind,factor);
#else
  (void)kind;(void)factor;
#endif
}
extern "C" int kpm_optical_gpu_consumed() {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_consumed();
#else
  return 0;
#endif
}
extern "C" int kpm_optical_gpu_download(int kind,double* values) {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_download(kind,values);
#else
  (void)kind;(void)values;return 1;
#endif
}
extern "C" void kpm_optical_gpu_end() {
#ifdef KPM_WITH_CUDA
  kpm_optical_cuda_end();
#endif
}
extern "C" int kpm_optical_gpu_stream(int n,int orders,int probes,const kpm::OpticalBatchRecord* record,
    double workspace_mb,const kpm::FastChebData* plan,double* trace_mass,char* error,int error_size) {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_stream(n,orders,probes,record,workspace_mb,plan,trace_mass,error,error_size);
#else
  (void)n;(void)orders;(void)probes;(void)record;(void)workspace_mb;
  (void)plan;(void)trace_mass;(void)error;(void)error_size;return 6;
#endif
}
extern "C" int kpm_optical_gpu_batch_capacity(int n,int orders,int probes,double workspace_mb,int fast,int maximum_row) {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_batch_capacity(n,orders,probes,workspace_mb,fast,maximum_row);
#else
  (void)n;(void)orders;(void)probes;(void)workspace_mb;(void)fast;(void)maximum_row;return 1;
#endif
}
extern "C" int kpm_optical_gpu_batch(int n,int orders,int probes,int capacity,int count,
    const kpm::OpticalBatchRecord* records,double workspace_mb,const kpm::FastChebData* plan,
    kpm::OpticalBatchConsumer consume,void* state,char* error,int error_size) {
#ifdef KPM_WITH_CUDA
  return kpm_optical_cuda_batch(n,orders,probes,capacity,count,records,workspace_mb,plan,consume,state,error,error_size);
#else
  (void)n;(void)orders;(void)probes;(void)capacity;(void)count;(void)records;(void)workspace_mb;
  (void)plan;(void)consume;(void)state;(void)error;(void)error_size;return 6;
#endif
}
extern "C" void kpm_optical_gpu_batch_release() {
#ifdef KPM_WITH_CUDA
  kpm_optical_cuda_batch_release();
#endif
}
extern "C" double kpm_wall_seconds() {
  using Clock=std::chrono::steady_clock;
  return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
}
extern "C" void kpm_profile_add(int phase,double seconds) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(active && phase>=0 && phase<kpm::PhaseCount)times[phase]+=std::max(0.0,seconds);
}
extern "C" double kpm_profile_value(int phase) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  return phase>=0 && phase<kpm::PhaseCount?times[phase]:0;
}
extern "C" void kpm_profile_count(int counter,long long value) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(active && counter>=0 && counter<kpm::CounterCount)counts[counter]+=value;
}
extern "C" void kpm_profile_max(int counter,long long value) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(active && counter>=0 && counter<kpm::CounterCount)counts[counter]=std::max(counts[counter],value);
}
extern "C" void kpm_profile_multi_fallback(const char* reason) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(active){++counts[kpm::MultiGpuFallbacks];multi_gpu_reason=reason?reason:"device worker failed";}
}
extern "C" void kpm_profile_scalar_note(const char* message) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(!active)return;
  const std::string text=message?message:"";
  // Keep actionable warnings; normal tuning/task diagnostics are internal.
  if(text.find("KPM multi-GPU K queue summary:")==0) {
    const auto value=[&](const char* key) {
      const auto begin=text.find(key);
      if(begin==std::string::npos)return std::string("unknown");
      const auto first=begin+std::char_traits<char>::length(key);
      return text.substr(first,text.find(' ',first)-first);
    };
    if(k_queue_summaries.size()<64)k_queue_summaries.push_back(
        "KPM GPU execution: devices used="+value("used_devices=")+
        ", concurrent="+value("peak_concurrent=")+", completed K="+value("completed_K=")+
        ", retries="+value("retries="));
    return;
  }
  if(text.find("KPM CPU K queue:")==0 || text.find("failed")!=std::string::npos || text.find("rejected")!=std::string::npos ||
      text.find("replay all")!=std::string::npos || text.find("K retry:")!=std::string::npos) {
    if(scalar_notes.size()<64)scalar_notes.push_back(text);
  }
}
extern "C" int kpm_k_device_count() {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_device_count();
#else
  return 0;
#endif
}
extern "C" int kpm_k_prepare(int n,int nnz,int* rows,int* columns,void* values,
    std::int64_t seed,int lanczos,void** snapshot,char* error,int size) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_prepare(n,nnz,rows,columns,values,seed,lanczos,snapshot,error,size);
#else
  (void)n;(void)nnz;(void)rows;(void)columns;(void)values;(void)seed;(void)lanczos;(void)snapshot;(void)error;(void)size;*snapshot=nullptr;return 4;
#endif
}
extern "C" void kpm_k_destroy(void* snapshot) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_destroy(snapshot);
#else
  (void)snapshot;
#endif
}
extern "C" int kpm_k_calibrate(void* snapshot,int orders,double* costs,char* error,int size) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_calibrate(snapshot,orders,costs,error,size);
#else
  (void)snapshot;(void)orders;(void)costs;(void)error;(void)size;return 4;
#endif
}
extern "C" int kpm_k_compute(void* snapshot,int orders,int probes,int projections,const std::int64_t* seeds,
    double* moments,int groups,const int* group,const void* phase,int orbitals,double trace,
    int period,const int* color,int block,int reuse,int bounded,double* center,double* width,
    double* timing,char* error,int size) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_compute(snapshot,orders,probes,projections,seeds,moments,groups,group,phase,orbitals,trace,period,color,block,reuse,bounded,center,width,timing,error,size);
#else
  (void)snapshot;(void)orders;(void)probes;(void)projections;(void)seeds;(void)moments;(void)groups;(void)group;(void)phase;(void)orbitals;(void)trace;(void)period;(void)color;(void)block;(void)reuse;(void)bounded;(void)center;(void)width;(void)timing;(void)error;(void)size;return 4;
#endif
}
extern "C" int kpm_k_safe_scale(void* snapshot) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_k_safe_scale(snapshot);
#else
  (void)snapshot;return 0;
#endif
}

extern "C" void kpm_profile_cpu_coefficients(std::int64_t real,std::int64_t imag,
    std::int64_t general,std::int64_t zero) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(!active)return;
  cpu_coefficients[0]+=real;cpu_coefficients[1]+=imag;
  cpu_coefficients[2]+=general;cpu_coefficients[3]+=zero;
}
extern "C" void kpm_profile_cpu_probe_reuse(int requested,int unique,double seconds) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(!active)return;
  cpu_probe_requested+=requested;cpu_probe_unique+=unique;++cpu_probe_batches;
  cpu_probe_scan+=seconds;
}
extern "C" void kpm_profile_cpu_factor(std::int64_t edges,std::int64_t groups,std::int64_t saved,
    int selected,double setup,double tuning) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;if(!active)return;
  cpu_factor_edges+=edges;cpu_factor_groups+=groups;cpu_factor_saved+=saved;cpu_factor_inspected+=edges>0;
  cpu_factor_selected+=selected!=0;cpu_factor_setup+=setup;cpu_options_tuning+=tuning;
}
extern "C" void kpm_profile_cpu_plan_cache() {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;if(active)++cpu_plan_cache_hits;
}
extern "C" void kpm_profile_cpu_options(double seconds) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;if(active)cpu_options_tuning+=seconds;
}
extern "C" void kpm_profile_cpu_tail(int width,int padded,int selected) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;if(!active)return;
  cpu_tail_active+=width;cpu_tail_padded+=padded;cpu_tail_selected+=selected!=0;
  if(selected)cpu_tail_bypassed+=padded-width;
}
extern "C" void kpm_profile_cpu_factor_screen(std::int64_t edges,std::int64_t products,std::int64_t saved,int reason) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;if(!active)return;
  ++cpu_factor_screened;cpu_factor_low_reuse+=reason==0;cpu_factor_screen_limit+=reason==2;
  cpu_sample_edges+=edges;cpu_sample_products+=products;cpu_sample_saved+=saved;
}
extern "C" void kpm_profile_cpu_layout(int reason,int flags) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(!active)return;
  cpu_pack_unavailable+=reason==0;cpu_pack_speed+=reason==2;cpu_pack_validation+=reason==3;
  cpu_real_calls+=(flags&1)!=0;cpu_pair_calls+=(flags&2)!=0;cpu_kernel_fallbacks+=(flags&4)!=0;
  cpu_wide_calls+=(flags&8)!=0;cpu_quad_calls+=(flags&16)!=0;cpu_classified_calls+=(flags&32)!=0;
}
extern "C" void kpm_profile_cpu_scalar(int lanes,int rhs,int threads,int packed,double packing,double recurrence) {
  kpm_profile_count(kpm::CpuScalarSimdCalls,1);
  kpm_profile_max(kpm::CpuScalarLanes,lanes);
  kpm_profile_max(kpm::CpuScalarRhs,rhs);
  kpm_profile_max(kpm::CpuScalarThreads,threads);
  kpm_profile_count(kpm::CpuScalarPacked,packed);
  kpm_profile_add(kpm::CpuScalarPack,packing);
  kpm_profile_add(kpm::CpuScalarWork,recurrence);
}
extern "C" void kpm_profile_cpu_stages(double initialize,double tuning,double reduce,double collect) {
  kpm_profile_add(kpm::CpuScalarInit,initialize);
  kpm_profile_add(kpm::CpuScalarTune,tuning);
  kpm_profile_add(kpm::CpuScalarReduce,reduce);
  kpm_profile_add(kpm::CpuScalarCollect,collect);
}
extern "C" int kpm_set_worker_device(int device) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_set_worker_device(device);
#else
  (void)device;return 4;
#endif
}
extern "C" int kpm_device_identity(char* identity,int size) {
#ifdef KPM_WITH_CUDA
  return kpm_cuda_device_identity(identity,size);
#else
  (void)identity;(void)size;return 4;
#endif
}
extern "C" void kpm_profile_bounds(int backend) {
  kpm_profile_count(backend<0?kpm::GpuBoundsFallbacks:kpm::CpuBoundsCalls,1);
}
extern "C" void kpm_profile_optical_cpu_block(int probes) {
  kpm_profile_count(kpm::OpticalCpuBlockCalls,1);
  kpm_profile_max(kpm::OpticalCpuMaxProbeBlock,probes);
}
extern "C" void kpm_profile_operator_reuse() {
  kpm_profile_count(kpm::OperatorReuses,1);
}
extern "C" void kpm_profile_scalar(int dimension,int nonzeros,int probes,int orders) {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  if(!active)return;
  if(counts[kpm::ScalarCalls]++==0) {
    counts[kpm::MinDimension]=counts[kpm::MaxDimension]=dimension;
    counts[kpm::MinNnz]=counts[kpm::MaxNnz]=nonzeros;
    counts[kpm::MinProbes]=counts[kpm::MaxProbes]=probes;
    counts[kpm::MinOrders]=counts[kpm::MaxOrders]=orders;
  } else {
    counts[kpm::MinNnz]=std::min(counts[kpm::MinNnz],static_cast<long long>(nonzeros));
    counts[kpm::MaxNnz]=std::max(counts[kpm::MaxNnz],static_cast<long long>(nonzeros));
    counts[kpm::MinDimension]=std::min(counts[kpm::MinDimension],static_cast<long long>(dimension));
    counts[kpm::MaxDimension]=std::max(counts[kpm::MaxDimension],static_cast<long long>(dimension));
    counts[kpm::MinProbes]=std::min(counts[kpm::MinProbes],static_cast<long long>(probes));
    counts[kpm::MaxProbes]=std::max(counts[kpm::MaxProbes],static_cast<long long>(probes));
    counts[kpm::MinOrders]=std::min(counts[kpm::MinOrders],static_cast<long long>(orders));
    counts[kpm::MaxOrders]=std::max(counts[kpm::MaxOrders],static_cast<long long>(orders));
  }
}
extern "C" void kpm_profile_finish() {
#ifdef KPM_WITH_CUDA
  const auto start=kpm_wall_seconds();
  kpm_cuda_release_workspace();
  kpm_optical_cuda_release_workspace();
  kpm_profile_add(kpm::GpuRelease,kpm_wall_seconds()-start);
#endif
}
extern "C" void kpm_profile_reset() {
  kpm_profile_finish();
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  cpu_pack_unavailable=cpu_pack_speed=cpu_pack_validation=0;
  cpu_real_calls=cpu_pair_calls=cpu_kernel_fallbacks=cpu_wide_calls=cpu_quad_calls=cpu_classified_calls=0;
  cpu_coefficients.fill(0);cpu_probe_requested=cpu_probe_unique=cpu_probe_batches=0;cpu_probe_scan=0;
  cpu_factor_edges=cpu_factor_groups=cpu_factor_saved=cpu_factor_inspected=cpu_factor_selected=0;
  cpu_tail_active=cpu_tail_padded=cpu_tail_selected=cpu_tail_bypassed=0;
  cpu_factor_screened=cpu_factor_low_reuse=cpu_factor_screen_limit=cpu_plan_cache_hits=0;
  cpu_sample_edges=cpu_sample_products=cpu_sample_saved=0;
  cpu_factor_setup=cpu_options_tuning=0;
  times.fill(0);counts.fill(0);multi_gpu_reason.clear();scalar_notes.clear();omitted_scalar_notes=0;multi_gpu_notes.clear();k_queue_summaries.clear();omitted_multi_gpu_notes=0;active=true;
}
std::vector<std::string> kpm::timing_report() {
  std::lock_guard<std::mutex> lock(profile_mutex);(void)lock;
  std::vector<std::string> result;
  const auto line=[&](const char* title,const std::vector<std::pair<const char*,double>>& entries) {
    std::ostringstream s;s<<title<<std::fixed<<std::setprecision(6);
    for(std::size_t i=0;i<entries.size();++i)s<<(i?", ":"")<<entries[i].first<<"="<<entries[i].second;
    result.push_back(s.str());
  };
  if(counts[ScalarCalls]) {
    std::ostringstream s;s<<"KPM scalar workload: calls="<<counts[ScalarCalls]
      <<", H dimension="<<counts[MinDimension]<<".."<<counts[MaxDimension]
      <<", input nnz="<<counts[MinNnz]<<".."<<counts[MaxNnz]
      <<", probes per call="<<counts[MinProbes]<<".."<<counts[MaxProbes]
      <<", moments="<<counts[MinOrders]<<".."<<counts[MaxOrders];result.push_back(s.str());
  }
  if(times[Assembly] || times[Prepare] || times[Bounds] || times[CpuExpansion])
    line("KPM host times (s): ",{{"assembly/export",times[Assembly]},{"preparation",times[Prepare]},
        {"bounds",times[Bounds]},{times[CpuKQueueWall]?"CPU recurrence (sum of K tasks)":"CPU recurrence",times[CpuExpansion]}});
  if(counts[CpuScalarSimdCalls]) {
    std::ostringstream s;s<<"KPM CPU scalar: "<<kpm_cpu_scalar_kernel()
        <<"; max lanes/tile="<<counts[CpuScalarLanes]<<"; max RHS/batch="<<counts[CpuScalarRhs]
        <<"; max team threads="<<counts[CpuScalarThreads]<<"; packed/direct calls="
        <<counts[CpuScalarPacked]<<"/"<<counts[CpuScalarSimdCalls]-counts[CpuScalarPacked]
        <<"; model="<<cpu_model();
    result.push_back(s.str());
    std::ostringstream plan;plan<<"KPM CPU execution: real-H calls="<<cpu_real_calls
        <<"; paired-probe calls="<<cpu_pair_calls<<"; quad-probe calls="<<cpu_quad_calls
        <<"; AVX-512 calls="<<cpu_wide_calls<<"; classified-H calls="<<cpu_classified_calls
        <<"; guarded kernel fallbacks="<<cpu_kernel_fallbacks
        <<"; packed rejected speed/validation="<<cpu_pack_speed<<"/"<<cpu_pack_validation
        <<"; packing unavailable="<<cpu_pack_unavailable;
    result.push_back(plan.str());
    std::ostringstream coefficients;coefficients<<"KPM CPU coefficients (stored offdiagonal CSR, exact zero): real="
        <<cpu_coefficients[0]<<"; imaginary="<<cpu_coefficients[1]
        <<"; general complex="<<cpu_coefficients[2]<<"; zero="<<cpu_coefficients[3];
    result.push_back(coefficients.str());
    if(cpu_probe_batches) {
      std::ostringstream reuse;reuse<<"KPM CPU probe reuse (initialized q0, exact Z4 phase): batches="<<cpu_probe_batches
          <<"; input RHS="<<cpu_probe_requested<<"; computed RHS="<<cpu_probe_unique
          <<"; reused RHS="<<cpu_probe_requested-cpu_probe_unique<<"; scan/compact_s="<<cpu_probe_scan;
      result.push_back(reuse.str());
    }
    if(cpu_factor_screened || cpu_tail_padded) {
      std::ostringstream screen;screen<<"KPM CPU coefficient screen: H="<<cpu_factor_screened
          <<"; skipped low reuse/limits="<<cpu_factor_low_reuse<<"/"<<cpu_factor_screen_limit
          <<"; sampled entries="<<cpu_sample_edges
          <<"; sampled products saved="<<cpu_sample_saved<<"/"<<cpu_sample_products;
      result.push_back(screen.str());
      std::ostringstream factor;factor<<"KPM CPU exact coefficient grouping: full scans="<<cpu_factor_inspected
          <<"; initial selections="<<cpu_factor_selected<<"; full-row entries="<<cpu_factor_edges
          <<"; coefficient groups="<<cpu_factor_groups
          <<"; eligible real products saved/RHS-step (sum of inspected H)="<<cpu_factor_saved
          <<"; setup_s="<<cpu_factor_setup<<"; tail/group pilot_s="<<cpu_options_tuning
          <<"; cached batch plans="<<cpu_plan_cache_hits;
      result.push_back(factor.str());
      std::ostringstream tail;tail<<"KPM CPU RHS tails: active="<<cpu_tail_active<<"; padded slots="<<cpu_tail_padded
          <<"; selected batches="<<cpu_tail_selected<<"; inactive slots bypassed="<<cpu_tail_bypassed;
      result.push_back(tail.str());
    }
    result.push_back(times[CpuKQueueWall]?
        "KPM CPU plan score: own-batch numeric worker elapsed; excludes other-K helping and queue wait.":
        "KPM CPU plan score: row-team elapsed; supported ISA/layout/pair candidates compared.");
    line(times[CpuKQueueWall]?"KPM CPU scalar times (s, sum of K tasks): ":"KPM CPU scalar times (s, included in CPU recurrence): ",
        {{"packing",times[CpuScalarPack]},{"batch compute/init",times[CpuScalarWork]}});
  }
  if(counts[CpuScalarSimdCalls])
    line("KPM CPU scalar stage elapsed (s, sum of K stages; includes pool helping/wait): ",
      {{"probe init/first-touch",times[CpuScalarInit]},{"plan validation/tuning",times[CpuScalarTune]},
       {"moment reductions",times[CpuScalarReduce]},{"batch accumulation",times[CpuScalarCollect]}});
  if(counts[ProviderReinits] || counts[ProviderKUpdates]) {
    std::ostringstream s;s<<"KPM provider: full initialization="<<counts[ProviderReinits]
      <<", structure-reusing k updates="<<counts[ProviderKUpdates]
      <<", resident H reused="<<counts[ProviderHReuses];result.push_back(s.str());
  }
  if(counts[OperatorReuses]) {
    std::ostringstream s;s<<"KPM prepared operator: CPU preparation/bounds reused="<<counts[OperatorReuses]
      <<", GPU matrix uploads reused="<<counts[GpuOperatorReuses];result.push_back(s.str());
  }
  if(counts[CpuBoundsCalls] || counts[GpuBoundsCalls] || counts[GpuBoundsFallbacks]) {
    std::ostringstream s;s<<"KPM bounds paths: CPU="<<counts[CpuBoundsCalls]<<", GPU="<<counts[GpuBoundsCalls]
      <<", GPU resource/numerical fallbacks="<<counts[GpuBoundsFallbacks];result.push_back(s.str());
  }
  if(counts[PipelineJobs])
    line("KPM pipeline (s, included in moments/assembly): ",{{"prefetched assembly",times[PipelineAssembly]},
      {"compute/assembly overlap",times[PipelineOverlap]},{"jobs",double(counts[PipelineJobs])}});
  if(counts[CommonDosReconstructions])result.push_back("KPM DOS reconstructed once from weighted moments (identical energy scale).");
  if(times[OpticalWall] || times[CarrierWall])
    line("KPM optics times (s): ",{{"optical moments",times[OpticalWall]},{"optical CPU",times[OpticalCpu]},
        {"carrier Lanczos",times[CarrierWall]},{"carrier CPU",times[CarrierCpu]},
        {"reconstruction",times[Reconstruction]}});
  if(times[OpticalCpuVectors] || times[OpticalCpuContract]) {
    line("KPM optical CPU work (s, included in optical CPU): ",
        {{"probe vectors",times[OpticalCpuVectors]},{"GEMM",times[OpticalCpuContract]},{"validation",times[OpticalCpuValidation]},
         {"two-energy bin projection",times[OpticalCpuGridProjection]}});
  }
  if(times[OpticalCpu] || times[OpticalCpuContract]) {
    result.push_back("KPM CPU model: "+cpu_model());
    const int threads=linked_blas_threads();
    std::ostringstream s;s<<"KPM CPU BLAS: threads="<<(threads>0?std::to_string(threads):"unknown")
        <<"; outer GEMM worker limit="<<kpm_blas_outer_threads()<<"; thread API="<<blas_thread_api();
    result.push_back(s.str());
  }
  if(counts[OpticalCpuBlockCalls]) {
    std::ostringstream s;s<<"KPM CPU CSR block recurrence: calls="<<counts[OpticalCpuBlockCalls]
        <<", max probes/block="<<counts[OpticalCpuMaxProbeBlock];result.push_back(s.str());
  }
  if(counts[OpticalCpuRecordBatches]) {
    std::ostringstream s;s<<"KPM CPU optical record batches: batches="<<counts[OpticalCpuRecordBatches]
        <<", records="<<counts[OpticalCpuBatchedRecords]<<", max requested recurrence team="<<counts[OpticalCpuProbeWorkers]
        <<", contraction groups="<<counts[OpticalCpuContractionGroups];result.push_back(s.str());
  }


  if(counts[OpticalCpuHistoryValues]) {
    std::ostringstream s;s<<"KPM CPU history validation: SIMD memory scan; complex values="
        <<counts[OpticalCpuHistoryValues];result.push_back(s.str());
  }
  if(counts[OpticalCpuGridRecords]) {
    std::ostringstream s;s<<"KPM CPU exact two-energy grid: records="<<counts[OpticalCpuGridRecords]
        <<", streamed probes="<<counts[OpticalCpuGridStreamProbes];result.push_back(s.str());
  }
  if(times[OpticalHostAdd])
    line("KPM optical host table accumulation (s): ",{{"add",times[OpticalHostAdd]}});
  if(counts[OpticalCpuReducedRecords]) {
    std::ostringstream s;s<<"KPM CPU optical direct accumulation: records="<<counts[OpticalCpuReducedRecords];
    result.push_back(s.str());
  }

  if(!times[GpuWork] && (times[TbpmPropagation] || times[TbpmFourier]))
    line("KPM TBPM compute times (s, included in optical CPU/CUDA): ",
        {{"filter/propagation/correlation",times[TbpmPropagation]},{"window/FFT",times[TbpmFourier]}});
  if(!times[GpuWork] && times[FastChebTransform])
    line("KPM FastCheb projection/FFT/correlation (included in optical/CUDA times): ",
        {{"seconds",times[FastChebTransform]},{"orbital/probe rows",double(counts[FastChebRows])}});
  if(counts[FastChebCpuProjectionBatches]) {
    std::ostringstream s;s<<"KPM FastCheb CPU grouped projection: batches="<<counts[FastChebCpuProjectionBatches]
        <<", projection GEMM groups="<<counts[FastChebCpuProjectionGemms];result.push_back(s.str());
  }
  if(times[FastChebProjection])
    line("KPM FastCheb CPU bin projection (s, included above): ",{{"BLAS",times[FastChebProjection]}});
  if(counts[MultiGpuFallbacks]) {
    std::ostringstream warning;warning<<"WARNING: KPM GPU fallbacks="<<counts[MultiGpuFallbacks];
    if(!multi_gpu_reason.empty())warning<<"; reason: "<<multi_gpu_reason;
    result.push_back(warning.str());
  }
  if(counts[MpiCalls]) {
    line("KPM MPI moment times (s, rank 0 wall): ",{{"total",times[MpiWall]},
      {"numeric/wait",times[MpiCompute]},{"communication",times[MpiCommunication]}});
    std::ostringstream s;s<<"KPM MPI moments: batches="<<counts[MpiCalls]
      <<", maximum active workers="<<counts[MpiWorkers]<<", common-bound retries="<<counts[MpiBoundRetries];
    result.push_back(s.str());
  }
  if(times[Reconstruction] && !times[OpticalWall] && !times[CarrierWall])
    line("KPM reconstruction/output time (s): ",{{"total",times[Reconstruction]}});
  if(times[CacheIo])line("KPM cache I/O time (s): ",{{"total",times[CacheIo]}});
  if(times[ScalarReconCompute] || times[ScalarFileOutput])
    line("KPM scalar output split (s, included in reconstruction/output): ",
      {{"reconstruction compute",times[ScalarReconCompute]},
       {"text formatting/write/close",times[ScalarFileOutput]},{"band-edge analysis",times[ScalarBandEdges]}});
  for(const auto& note:scalar_notes)result.push_back(note);
  for(const auto& note:k_queue_summaries)result.push_back(note);
  active=false;return result;
}
extern "C" void kpm_profile_cpu_grid_stream(double vectors,double projection) {
  kpm_profile_add(kpm::OpticalCpuVectors,vectors);
  kpm_profile_add(kpm::OpticalCpuGridProjection,projection);
}
