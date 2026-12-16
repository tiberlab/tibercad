/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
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
