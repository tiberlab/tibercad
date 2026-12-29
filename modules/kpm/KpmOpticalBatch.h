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
 * \file KpmOpticalBatch.h
 * \brief Cross-language descriptors for optical recurrence batches.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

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
  // Optional CUDA table; valid until the next synchronous record callback.
  double* table=nullptr;
};
using OpticalBatchConsumer=void(*)(int,double,void*); // sum of probe masses
using OpticalCpuPrepare=void(*)(int,int,const void*,const void*,void*);
using OpticalCpuConsumer=void(*)(int,double,const void*,const void*,void*);
}
extern "C" {
// Check both complex histories without modifying values; profile validation separately.
int kpm_optical_cpu_validate_history(std::size_t count,const void* left,const void* right);
// Status 6 requests the history-backed path before any record is accumulated.
// CPU modes: 0 grouped tables, 1 FastCheb, 2 exact grid, 3 per-record cache tables.
// Modes 1/2/3 return strided histories; modes 2/3 require prepare.
// FastCheb validates its record view during FFT input preparation. Two-energy
// validates the full batch before projection/contraction.
int kpm_optical_cpu_batch_capacity(int n,int orders,int probes,double workspace_mb,int mode,int weights);
int kpm_optical_cpu_batch(int n,int orders,int probes,int capacity,int count,
    const kpm::OpticalBatchRecord*,double workspace_mb,int mode,double* const* totals,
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
