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
 * \file KpmTbpmData.h
 * \brief Shared data contracts for time-propagation calculations.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_TBPM_DATA_H
#define TC_KPM_TBPM_DATA_H
#include "KpmOpticalBatch.h"
#include <complex>
namespace kpm {
// Time is tau=t/hbar in eV^-1. H supplied to the core is (H-center)/half.
// The common center phase cancels between the two correlation legs.
struct TbpmData {
  int steps=0,fft_size=0,orders=0,window_orders=0;
  double dt=0,sigma=0;
  const std::complex<double>* propagation=nullptr;
  const double *initial_window=nullptr,*final_window=nullptr;
};
}
extern "C" int kpm_tbpm_record(int,const kpm::OpticalBatchRecord*,const kpm::TbpmData*,
    int,int,double,int,double,double,double*,char*,int);
#endif
