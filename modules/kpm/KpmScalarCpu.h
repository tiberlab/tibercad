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
void* kpm_cpu_plan_create(int n,int lanes,const int* rows,const int* columns,const void* values,
    const double* diagonal,const void* mr,const void* mc,const void* me,
    const void* packed_rows,const void* packed_columns,const void* packed_real,const void* packed_imag);
void* kpm_cpu_plan_classified(void* packed,std::int64_t reserved);
void kpm_profile_cpu_coefficients(std::int64_t real,std::int64_t imag,std::int64_t general,std::int64_t zero);
void kpm_profile_cpu_probe_reuse(int requested,int unique,double seconds);
int kpm_cpu_unique_probes(int n,int lanes,int width,int orders,double* vectors,int* owners);
void kpm_cpu_expand_probes(int orders,int width,const int* owners,double* moments);
void kpm_cpu_plan_destroy(void* plan);
void kpm_cpu_plan_rows(void* plan,int first,int last,int blocks,int partial_stride,
    const double* input,double* previous,double alpha,double beta,double* inner,double* norm);
int kpm_cpu_plan_validate(void* plan,int blocks,const double* input,double* previous);
int kpm_cpu_plan_wide_available(void* plan);
void kpm_cpu_plan_isa(void* plan,int wide);
double kpm_cpu_pool_last_work();
void kpm_cpu_plan_groups(void* plan,int groups);
void kpm_cpu_plan_pair(void* plan,int enabled);
int kpm_cpu_plan_flags(void* plan);
void kpm_profile_cpu_layout(int reason,int flags);
void kpm_profile_cpu_scalar(int lanes,int rhs,int threads,int packed,double packing,double recurrence);
}
#endif
