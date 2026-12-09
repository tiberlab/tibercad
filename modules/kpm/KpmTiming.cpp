/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmTiming.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <sstream>
#include <utility>
#ifdef KPM_WITH_CUDA
extern "C" void kpm_cuda_release_workspace();
extern "C" void kpm_optical_cuda_release_workspace();
#endif
namespace {
thread_local std::array<double,kpm::PhaseCount> times{};
thread_local std::array<long long,kpm::CounterCount> counts{};
thread_local bool active=false;
}
extern "C" double kpm_wall_seconds() {
  using Clock=std::chrono::steady_clock;
  return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
}
extern "C" void kpm_profile_add(int phase,double seconds) {
  if(active && phase>=0 && phase<kpm::PhaseCount)times[phase]+=std::max(0.0,seconds);
}
extern "C" double kpm_profile_value(int phase) {
  return phase>=0 && phase<kpm::PhaseCount?times[phase]:0;
}
extern "C" void kpm_profile_count(int counter,long long value) {
  if(active && counter>=0 && counter<kpm::CounterCount)counts[counter]+=value;
}
extern "C" void kpm_profile_scalar(int dimension,int nonzeros,int probes,int orders) {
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
  kpm_profile_finish();times.fill(0);counts.fill(0);active=true;
}
std::vector<std::string> kpm::timing_report() {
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
  if(times[OpticalWall] || times[CarrierWall])
    line("KPM optics times (s): ",{{"optical moments",times[OpticalWall]},{"optical CPU",times[OpticalCpu]},
        {"carrier Lanczos",times[CarrierWall]},{"carrier CPU",times[CarrierCpu]},
        {"reconstruction",times[Reconstruction]}});
  if(times[GpuWall] || times[GpuInit]) {
    line("KPM CUDA wall times (s): ",{{"init/check",times[GpuInit]},{"expansions",times[GpuWall]},{"setup",times[GpuSetup]},
      {"probe seeds",times[GpuSeeds]},{"submit/wait/post",std::max(0.0,times[GpuWall]-times[GpuSetup]-times[GpuSeeds])},
      {"workspace release",times[GpuRelease]}});
    // Stream intervals are INCLUDED in CUDA wall time. They are not additive
    // with host times and include any gaps in feeding the stream from the host.
    line("KPM CUDA stream times (s, included in wall): ",{{"H2D",times[GpuUpload]},
      {"kernels",times[GpuKernels]},{"D2H",times[GpuDownload]}});
    std::ostringstream s;s<<"KPM CUDA paths: scalar fused="<<counts[Fused]<<", scalar streamed="<<counts[Streamed]
      <<", buffer allocations="<<counts[Allocations]<<", scalar kernel launches="<<counts[Launches];result.push_back(s.str());
  }
  if(times[Reconstruction] && !times[OpticalWall] && !times[CarrierWall])
    line("KPM reconstruction/output time (s): ",{{"total",times[Reconstruction]}});
  if(times[CacheIo])line("KPM cache I/O time (s): ",{{"total",times[CacheIo]}});
  active=false;return result;
}
