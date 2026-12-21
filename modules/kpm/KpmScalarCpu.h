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
 * \file KpmScalarCpu.h
 * \brief CPU scalar KPM kernels and runtime kernel selection.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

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
void kpm_cpu_plan_width(void* plan,int width);
void kpm_cpu_plan_optimize(void* plan,int tiles,const int* first,const int* last,int blocks,int allocated_blocks,
    int orders,std::int64_t reserved,const double* input,double* previous,double* inner,double* norm);
void kpm_profile_cpu_factor(std::int64_t edges,std::int64_t groups,std::int64_t saved,int selected,
    double setup,double tuning);
void kpm_profile_cpu_options(double seconds);
void kpm_profile_cpu_plan_cache();
void kpm_profile_cpu_factor_screen(std::int64_t edges,std::int64_t products,std::int64_t saved,int reason);
void kpm_profile_cpu_tail(int width,int padded,int selected);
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
