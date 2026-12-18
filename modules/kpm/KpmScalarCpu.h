/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_SCALAR_CPU_H
#define TC_KPM_SCALAR_CPU_H
#include <cstdint>
extern "C" {
std::int64_t kpm_cpu_workspace_budget();
std::int64_t kpm_cpu_pack_budget(std::int64_t reserved);
const char* kpm_cpu_scalar_kernel();
void kpm_cpu_scalar_rows(int n,int lanes,int first,int last,const int* rows,const int* columns,
    const void* values,const double* diagonal,const void* mr,const void* mc,const void* me,
    const void* packed_rows,const void* packed_columns,const void* packed_real,const void* packed_imag,
    const double* input,double* previous,double alpha,double beta,double* inner,double* norm);
void kpm_profile_cpu_plan(int requested,int selected,int reason,double reference,double chosen,double tuning);
void kpm_profile_cpu_scalar(int lanes,int rhs,int threads,int packed,double packing,double recurrence);
}
#endif
