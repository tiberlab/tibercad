/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_OPTICAL_BATCH_H
#define TC_KPM_OPTICAL_BATCH_H
#include "KpmFastChebData.h"
#include <cstddef>
#include <cstdint>
namespace kpm {
// Host-only descriptors. Matrices, filters and callback state remain owned by
// the provider/root thread until the synchronous batch call has returned.
constexpr int optical_batch_max_filter=65536;
struct OpticalBatchRecord {
  const int *hr=nullptr,*hc=nullptr,*pr=nullptr,*pc=nullptr;
  const void *hv=nullptr,*pv=nullptr;
  const double *initial=nullptr,*final=nullptr;
  int ni=0,nf=0,kind=0;
  std::int64_t seed=1,operator_tag=0;
  double factor=1;
};
using OpticalBatchConsumer=void(*)(int,double,void*); // sum of probe masses
using OpticalCpuPrepare=void(*)(int,int,const void*,const void*,void*);
using OpticalCpuConsumer=void(*)(int,double,const void*,const void*,void*);
}
extern "C" {
// Check both complex histories without modifying values; profile validation separately.
int kpm_optical_cpu_validate_history(std::size_t count,const void* left,const void* right);
// Status 6 requests the history-backed path before any record is accumulated.
// Capacity modes: 0 moment tables, 1 angular projection, 2 analytic bin projection.
int kpm_optical_cpu_batch_capacity(int n,int orders,int probes,double workspace_mb,int fast,int weights);
// A nonzero fast flag returns validated vector histories through callbacks.
int kpm_optical_cpu_batch(int n,int orders,int probes,int capacity,int count,
    const kpm::OpticalBatchRecord*,double workspace_mb,int fast,double* const* totals,
    kpm::OpticalCpuPrepare,void*,kpm::OpticalCpuConsumer,void*,char* error,int error_size);
void kpm_optical_cpu_batch_release();
int kpm_optical_gpu_stream(int n,int orders,int probes,const kpm::OpticalBatchRecord*,
    double workspace_mb,const kpm::FastChebData*,double* trace_mass,char* error,int error_size);
int kpm_optical_gpu_batch_capacity(int n,int orders,int probes,double workspace_mb,int fast,int maximum_row);
int kpm_optical_gpu_batch(int n,int orders,int probes,int capacity,int count,
    const kpm::OpticalBatchRecord*,double workspace_mb,const kpm::FastChebData*,
    kpm::OpticalBatchConsumer,void*,char* error,int error_size);
void kpm_optical_gpu_batch_release();
}
#endif
