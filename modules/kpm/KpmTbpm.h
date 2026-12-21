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
 * \file KpmTbpm.h
 * \brief Host orchestration of time-propagation optical calculations.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_TBPM_H
#define TC_KPM_TBPM_H
#include "KpmTbpmData.h"
#include "KpmOccupation.h"
#include <complex>
#include <limits>
#include <stdexcept>
namespace kpm {
// Stochastic Kubo correlation with a=A*r, b=B^2*v*a and both +/- time:
// Tr[A^2 U^dagger v U B^2 v], retaining real spectral weights (not Re C(t)).
// A/B include window and sqrt occupation.
// See Yuan, De Raedt & Katsnelson, PRB 82, 115448 (2010), Sec. V / App. A.
// Gaussian time broadening and finite-M window amplitudes are specific to
// this implementation; they are not the two_energy Jackson reconstruction.
class Tbpm {
  static constexpr double pi=occupation_detail::pi;
  TbpmData data_;
  std::vector<std::complex<double>> propagation_;
  std::vector<double> initial_,final_;
 public:
  Tbpm(const OpticalOptions& o,double center,double half) {
    // sigma is an energy standard deviation, not a Jackson FWHM.
    data_.sigma=o.tbpm_broadening>0?o.tbpm_broadening:pi*half/o.moments;
    const double limit=pi/(1.1*std::max(2*half+8*data_.sigma,o.photon[1])); // Include Gaussian tails in the alias guard.
    data_.dt=o.tbpm_time_step>0?o.tbpm_time_step/0.6582119569509067:limit; // fs -> eV^-1
    if(!std::isfinite(data_.dt) || data_.dt<=0 || data_.dt>limit*(1+1e-12))
      throw std::runtime_error("TBPM time_step_fs violates the shared spectral-bound Nyquist limit.");
    const double steps=std::ceil(8/(data_.sigma*data_.dt))+1;
    if(!std::isfinite(steps) || steps<2 || steps>double(1<<24))
      throw std::runtime_error("TBPM time grid is too large; increase tbpm_broadening_eV or time_step_fs.");
    data_.steps=int(steps);data_.fft_size=64;
    while(data_.fft_size<8LL*data_.steps)data_.fft_size*=2;
    // A factorial majorant bounds the discarded Bessel tail, rather than
    // accepting a single accidentally small J_m. Tolerance is for the full run.
    const long double z=half*data_.dt,tolerance=1e-13L/data_.steps;
    long double bound=std::exp(z*z/4);
    int order=0;
    for(;order<256;++order) {
      if(order>0)bound*=z/(2*order);
      const long double next=bound*z/(2*(order+1));
      const long double ratio=z/(2*(order+2));
      if(order>=2 && ratio<1 && 2*next/(1-ratio)<tolerance)break;
    }
    if(order==256)throw std::runtime_error("TBPM propagator polynomial did not converge.");
    for(int m=0;m<=order;++m)
      propagation_.push_back((m?2.0:1.0)*std::cyl_bessel_j(double(m),double(z))*
          std::polar(1.0,-0.5*pi*m));
    // Exact interval coefficients followed by Jackson damping. Applying these
    // amplitudes on both trace legs gives W_M(H)^2, approaching sharp windows
    // as M increases. This finite-M window differs from two_energy bin integrals.
    const auto window=[&](const std::array<double,2>& range) {
      const double low=std::max(-1.0,std::min(1.0,(range[0]-center)/half));
      const double high=std::max(-1.0,std::min(1.0,(range[1]-center)/half));
      const double a=std::acos(low),b=std::acos(high),angle=pi/(o.moments+1),cot=1/std::tan(angle);
      std::vector<double> c(o.moments,0);c[0]=(a-b)/pi;
      for(int m=1;m<o.moments;++m) {
        const double g=((o.moments-m+1)*std::cos(m*angle)+std::sin(m*angle)*cot)/(o.moments+1);
        c[m]=4*std::cos(m*(a+b)*0.5)*std::sin(m*(a-b)*0.5)/(pi*m)*g;
      }
      return c;
    };
    initial_=window(o.valence);final_=window(o.conduction);
    data_.orders=int(propagation_.size());data_.window_orders=o.moments;
    data_.propagation=propagation_.data();data_.initial_window=initial_.data();data_.final_window=final_.data();
  }
  Tbpm(const Tbpm&)=delete;
  Tbpm& operator=(const Tbpm&)=delete;
  const TbpmData& data()const{return data_;}
  int record(int n,const OpticalBatchRecord& record,const OpticalOptions& o,bool gpu,
      double* output,char* error,int error_size)const {
    return kpm_tbpm_record(n,&record,&data_,o.probes,gpu?1:0,o.workspace_mb,o.photon_points,
        o.photon[0],o.photon[1],output,error,error_size);
  }
};
}
#endif
