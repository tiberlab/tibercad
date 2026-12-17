/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmTiming.h"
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
// Provider assembly and compute-only GPU workers can overlap.
std::mutex profile_mutex;
std::array<double,kpm::PhaseCount> times{};
std::array<long long,kpm::CounterCount> counts{};
bool active=false;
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
  std::lock_guard<std::mutex> lock(profile_mutex);
  if(active && phase>=0 && phase<kpm::PhaseCount)times[phase]+=std::max(0.0,seconds);
}
extern "C" double kpm_profile_value(int phase) {
  std::lock_guard<std::mutex> lock(profile_mutex);
  return phase>=0 && phase<kpm::PhaseCount?times[phase]:0;
}
extern "C" void kpm_profile_count(int counter,long long value) {
  std::lock_guard<std::mutex> lock(profile_mutex);
  if(active && counter>=0 && counter<kpm::CounterCount)counts[counter]+=value;
}
extern "C" void kpm_profile_max(int counter,long long value) {
  std::lock_guard<std::mutex> lock(profile_mutex);
  if(active && counter>=0 && counter<kpm::CounterCount)counts[counter]=std::max(counts[counter],value);
}
extern "C" void kpm_profile_multi_fallback(const char* reason) {
  std::lock_guard<std::mutex> lock(profile_mutex);
  if(active){++counts[kpm::MultiGpuFallbacks];multi_gpu_reason=reason?reason:"device worker failed";}
}
extern "C" void kpm_profile_scalar_note(const char* message) {
  std::lock_guard<std::mutex> lock(profile_mutex);
  if(!active)return;
  const std::string text=message?message:"";
  // Keep final whole-K timings even when a large grid exhausts task logs.
  if(text.find("KPM multi-GPU K queue summary:")==0 || text.find("KPM multi-GPU K worker:")==0) {
    if(k_queue_summaries.size()<64)k_queue_summaries.push_back(text);
    return;
  }
  if(text.compare(0,14,"KPM multi-GPU ")==0) {
    if(multi_gpu_notes.size()<512)multi_gpu_notes.push_back(text);
    else ++omitted_multi_gpu_notes;
    return;
  }
  if(scalar_notes.size()<256)scalar_notes.push_back(text);
  else ++omitted_scalar_notes;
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
  std::lock_guard<std::mutex> lock(profile_mutex);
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
  std::lock_guard<std::mutex> lock(profile_mutex);
  times.fill(0);counts.fill(0);multi_gpu_reason.clear();scalar_notes.clear();omitted_scalar_notes=0;multi_gpu_notes.clear();k_queue_summaries.clear();omitted_multi_gpu_notes=0;active=true;
}
std::vector<std::string> kpm::timing_report() {
  std::lock_guard<std::mutex> lock(profile_mutex);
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
        {"bounds",times[Bounds]},{"CPU recurrence",times[CpuExpansion]}});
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
  if(counts[OpticalRecordBatches]) {
    std::ostringstream s;s<<"KPM CUDA optical record batches: batches="<<counts[OpticalRecordBatches]
        <<", records="<<counts[OpticalBatchedRecords]<<", max records/batch="<<counts[OpticalMaxBatchRecords]
        <<", max probe CTAs/launch="<<counts[OpticalMaxBatchBlocks]
        <<", max resident CTAs/SM="<<counts[OpticalGpuBatchResidentBlocks]
        <<", max registers/thread="<<counts[OpticalGpuMaxRegisters]
        <<", reduced-CSR-cache batches="<<counts[OpticalGpuNarrowCacheBatches]
        <<", grouped GEMMs="<<counts[OpticalGpuGroupedGemms];result.push_back(s.str());
  }
  if(counts[OpticalBlockRecords] || counts[OpticalStreamRecords]) {
    std::ostringstream s;s<<"KPM CUDA CSR block recurrence: records="<<counts[OpticalBlockRecords]
        <<", cooperative launches="<<counts[OpticalCooperativeLaunches]
        <<", FastCheb streaming records="<<counts[OpticalStreamRecords];result.push_back(s.str());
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
  if(counts[OpticalDeviceRecords]) {
    std::ostringstream s;s<<"KPM CUDA optical device accumulation: records="<<counts[OpticalDeviceRecords]
        <<", downloaded total tables="<<counts[OpticalDeviceTables];result.push_back(s.str());
  }
  if(times[TbpmPropagation] || times[TbpmFourier])
    line("KPM TBPM compute times (s, included in optical CPU/CUDA): ",
        {{"filter/propagation/correlation",times[TbpmPropagation]},{"window/FFT",times[TbpmFourier]}});
  if(times[FastChebTransform])
    line("KPM FastCheb projection/FFT/correlation (included in optical/CUDA times): ",
        {{"seconds",times[FastChebTransform]},{"orbital/probe rows",double(counts[FastChebRows])}});
  if(counts[FastChebCpuProjectionBatches]) {
    std::ostringstream s;s<<"KPM FastCheb CPU grouped projection: batches="<<counts[FastChebCpuProjectionBatches]
        <<", projection GEMM groups="<<counts[FastChebCpuProjectionGemms];result.push_back(s.str());
  }
  if(times[FastChebProjection])
    line("KPM FastCheb CPU bin projection (s, included above): ",{{"BLAS",times[FastChebProjection]}});
  if(times[OpticalGpuVectors] || times[OpticalGpuContract] || times[FastChebGpuProjection])
    line("KPM optical CUDA kernel split (s, included in GPU kernels): ",
        {{"probe vectors",times[OpticalGpuVectors]},{"moment contraction/validation/accumulation",times[OpticalGpuContract]},
         {"bin projection",times[FastChebGpuProjection]}});
  if(counts[FastChebGpuBlasRows] || counts[FastChebGpuFftRows]) {
    std::ostringstream s;s<<"KPM FastCheb CUDA projection rows: cuBLAS="<<counts[FastChebGpuBlasRows]
        <<", angular cuFFT="<<counts[FastChebGpuFftRows];result.push_back(s.str());
  }
  if(times[GpuWall] || times[GpuInit] || times[GpuKQueueWall]) {
    line("KPM CUDA wall times (s): ",{{"init/check",times[GpuInit]},{"expansions",times[GpuWall]},
      {"GPU bounds (included in host bounds)",times[GpuBounds]},{"workspace release",times[GpuRelease]}});
    if(times[GpuKQueueWall])
      line("KPM CUDA K queue wall (s, includes serial assembly/preparation): ",{{"total",times[GpuKQueueWall]}});
    line("KPM CUDA task times (s, sum across overlapping devices): ",{{"total",times[GpuWork]},
      {"setup",times[GpuSetup]},{"probe seeds",times[GpuSeeds]},{"kernel/layout/graph selection (included)",times[GpuTune]},
      {"submit/wait/post",std::max(0.0,times[GpuWork]-times[GpuSetup]-times[GpuSeeds])}});
    // Intervals can overlap across GPUs and upload/compute streams.
    line("KPM CUDA stream times (s, sum, included in GPU tasks/bounds): ",{{"H2D",times[GpuUpload]},
      {"kernels",times[GpuKernels]},{"D2H",times[GpuDownload]}});
    std::ostringstream s;s<<"KPM CUDA scalar paths: fused="<<counts[Fused]<<", scalar streamed="<<counts[Streamed]
      <<", buffer allocations="<<counts[Allocations]<<", scalar kernel launches="<<counts[Launches]
      <<", trial kernels="<<counts[ScalarTrialKernels]<<", graph replays (trial+production)="<<counts[ScalarGraphReplays];result.push_back(s.str());
    std::ostringstream f;f<<"KPM CUDA scalar sparse formats actually used: CSR calls="<<counts[CsrCalls]
      <<", BSR calls="<<counts[BsrCalls]<<", BSR fallbacks to CSR (ineligible or slower)="<<counts[BsrFallbacks]
      <<", BSR tiled batches="<<counts[BsrTiledBatches]
      <<", CSR cooperative batches="<<counts[CsrCooperativeBatches]
      <<", locally sorted CSR batches="<<counts[CsrSortedBatches];
    if(counts[BsrLogicalEntries]) f<<", BSR stored/logical entries="<<std::fixed<<std::setprecision(3)
      <<double(counts[BsrStoredEntries])/counts[BsrLogicalEntries];
    result.push_back(f.str());
    if(counts[MaxGpuDevices] || counts[MultiGpuFallbacks]) {
      std::ostringstream m;m<<"KPM multi-GPU: maximum devices="<<counts[MaxGpuDevices]
        <<", partitioned calls="<<counts[MultiGpuCalls]<<", single-device fallbacks="<<counts[MultiGpuFallbacks];
      if(!multi_gpu_reason.empty())m<<"; reason: "<<multi_gpu_reason;result.push_back(m.str());
    }
    if(counts[OpticalHistoryCalls] || counts[CarrierHistoryCalls]) {
      std::ostringstream o;o<<"KPM GPU history reuse: optical cached orders (sum/calls)="
        <<counts[OpticalCachedOrders]<<"/"<<counts[OpticalHistoryCalls]
        <<", carrier cached steps (sum/calls)="<<counts[CarrierCachedSteps]<<"/"<<counts[CarrierHistoryCalls]
        <<", overlapped optical uploads="<<counts[OpticalOverlapTiles]<<", optical H reuse="<<counts[OpticalHReuses]
        <<", optical probe batches="<<counts[OpticalProbeBatches]<<", optical DGEMMs="<<counts[OpticalGemmCalls]
        <<", optical batches with tiled output="<<counts[OpticalTiledBatches]
        <<", carrier probe batches="<<counts[CarrierProbeBatches];
      result.push_back(o.str());
      if(counts[OpticalCustomLaunches]) {
        std::ostringstream c;
        c<<"KPM optical CUDA work: filter H-vector applications="<<counts[OpticalFilterSteps]
            <<", Chebyshev H/P-vector applications="<<counts[OpticalRecurrenceSteps]
            <<", application kernel launches="<<counts[OpticalCustomLaunches]
            <<", DGEMM calls="<<counts[OpticalGemmCalls]
            <<", occupation filter device reuses="<<counts[OpticalFilterReuses]
            <<" (application launches exclude validation/accumulation kernels, FFT kernels and cuBLAS; scalar path counters exclude optics)";
        result.push_back(c.str());
      }
    }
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
  if(times[ScalarRecurrence] || times[ScalarTuneDevice]) {
    line("KPM CUDA scalar measured work (s; production excludes tuning): ",
      {{"probe initialization",times[ScalarInit]},{"recurrence",times[ScalarRecurrence]},
       {"reduction",times[ScalarReduction]},{"tuning GPU trials",times[ScalarTuneDevice]},
       {"layout host/upload wall",times[ScalarLayoutHost]},{"graph build wall",times[ScalarGraphBuild]},
       {"scratch validation wall",times[ScalarValidation]}});
    for(const auto& note:scalar_notes)result.push_back(note);
    if(omitted_scalar_notes)result.push_back("KPM CUDA scalar diagnostics: omitted "+
        std::to_string(omitted_scalar_notes)+" further lines (256-line cap).");
  }
  if(times[GpuDynamicCalibration])
    line("KPM multi-GPU calibration wall (s, sum across overlapping devices): ",
      {{"total",times[GpuDynamicCalibration]}});
  if(times[ScalarReconCompute] || times[ScalarFileOutput])
    line("KPM scalar output split (s, included in reconstruction/output): ",
      {{"reconstruction compute",times[ScalarReconCompute]},
       {"text formatting/write/close",times[ScalarFileOutput]},{"band-edge analysis",times[ScalarBandEdges]}});
  for(const auto& note:multi_gpu_notes)result.push_back(note);
  if(omitted_multi_gpu_notes)result.push_back("KPM multi-GPU diagnostics: omitted "+
      std::to_string(omitted_multi_gpu_notes)+" further lines (512-line cap).");
  for(const auto& note:k_queue_summaries)result.push_back(note);
  active=false;return result;
}
extern "C" void kpm_profile_cpu_grid_stream(double vectors,double projection) {
  kpm_profile_add(kpm::OpticalCpuVectors,vectors);
  kpm_profile_add(kpm::OpticalCpuGridProjection,projection);
}
