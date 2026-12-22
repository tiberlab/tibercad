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
 * \file KpmSnapshot.h
 * \brief Transfer of prepared numerical state between KPM workers.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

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
