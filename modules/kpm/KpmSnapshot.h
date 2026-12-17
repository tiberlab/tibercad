/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_SNAPSHOT_H
#define TC_KPM_SNAPSHOT_H
#include <cstdint>
// Internal core ABI. Snapshots own compacted/scaled CSR, diagonal and mirror
// indices. Only prepare enters Fortran; all other operations are compute-only.
extern "C" {
int kpm_set_worker_device(int device);
int kpm_k_device_count();
int kpm_k_prepare(int n,int nnz,int* rows,int* columns,void* values,
    std::int64_t seed,int lanczos,void** snapshot,char* error,int size);
void kpm_k_destroy(void* snapshot);
int kpm_k_calibrate(void* snapshot,int orders,double* costs,char* error,int size);
int kpm_k_compute(void* snapshot,int orders,int probes,int projections,const std::int64_t* seeds,
    double* moments,int groups,const int* group,const void* phase,int orbitals,double trace,
    int period,const int* color,int block,int reuse,int bounded,double* center,double* width,
    double* timing,char* error,int size);
int kpm_k_safe_scale(void* snapshot);
}
#endif
