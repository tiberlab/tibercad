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
 * \file KpmOccupation.h
 * \brief Occupation factors and spectral filter coefficients.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_OCCUPATION_H
#define TC_KPM_OCCUPATION_H
#include "KpmOptics.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace kpm {
inline constexpr int occupation_filter_max_orders=65536;
namespace occupation_detail {
constexpr double pi=3.1415926535897932384626433832795;
constexpr long double precise_pi=3.1415926535897932384626433832795L;
inline double node_energy(std::size_t j,std::size_t samples,double center,double half)
{
  // Avoid cancellation of center + half*cos(theta) near a narrow semiconductor gap.
  return static_cast<double>(static_cast<long double>(center)+static_cast<long double>(half)*
      std::cos(precise_pi*(j+0.5L)/samples));
}
inline void fft(std::vector<std::complex<double>>& data,bool inverse)
{
  const auto n=data.size();
  for(std::size_t i=1,j=0;i<n;++i) {
    auto bit=n>>1;
    for(;j&bit;bit>>=1)j^=bit;
    j^=bit;if(i<j)std::swap(data[i],data[j]);
  }
  for(std::size_t length=2;length<=n;length<<=1) {
    const double angle=(inverse?2:-2)*pi/length;
    const auto root=std::polar(1.0,angle);
    for(std::size_t first=0;first<n;first+=length) {
      std::complex<double> phase=1;
      for(std::size_t j=0;j<length/2;++j) {
        const auto a=data[first+j],b=phase*data[first+j+length/2];
        data[first+j]=a+b;data[first+j+length/2]=a-b;
        // Re-anchor twiddles to prevent long FFT stages losing filter accuracy.
        if((j&15)==15)phase=std::polar(1.0,angle*(j+1));else phase*=root;
      }
    }
  }
  if(inverse)for(auto& x:data)x/=double(n);
}
inline double fermi(double energy,double mu,double temperature)
{
  const double thermal=8.617333262145e-5*temperature;
  if(thermal==0)return energy<mu?1.0:(energy>mu?0.0:0.5);
  const double x=(energy-mu)/thermal;
  const double a=std::exp(-std::abs(x));
  return x>=0?a/(1+a):1/(1+a);
}
// I_t(25,25): a nonnegative C^24 partition that is exactly flat outside
// the user-declared band-separation interval. Evaluate both tails directly;
// subtracting a nearly unit CDF would corrupt tiny carrier populations.
inline double band_step(double t)
{
  if(t<=0)return 0;if(t>=1)return 1;
  if(t>0.5)return 1-band_step(1-t);
  double choose=1;
  for(int j=1;j<=25;++j)choose*=double(50-j)/j;
  double term=choose*std::pow(t,25)*std::pow(1-t,24),sum=term;
  for(int j=26;j<=49;++j){term*=double(50-j)/j*t/(1-t);sum+=term;}
  return sum;
}
template<class Function>
std::vector<double> coefficients(std::size_t samples,const Function& function,double center,double half)
{
  std::vector<std::complex<double>> data(2*samples);
  for(std::size_t j=0;j<samples;++j) {
    const double value=function(node_energy(j,samples,center,half));
    data[j]=data[2*samples-1-j]=value;
  }
  fft(data,false);
  std::vector<double> c(samples/2);
  for(std::size_t m=0;m<c.size();++m)
    c[m]=(data[m]*std::polar(1.0,-pi*m/(2*samples))).real()/samples;
  c[0]*=0.5;
  return c;
}
template<class Function>
std::vector<double> approximate(const Function& function,double center,double half,int zero_temperature_orders)
{
  // Occupation accuracy is independent of the output Jackson resolution.
  // Oversampled DCT checks avoid an O(degree^2) direct evaluation of the filter.
  constexpr std::size_t limit=2*occupation_filter_max_orders;
  for(std::size_t samples=256;samples<=limit;samples*=2) {
    if(zero_temperature_orders && samples<std::size_t(2)*zero_temperature_orders)continue;
    auto c=coefficients(samples,function,center,half);
    if(zero_temperature_orders) {
      c.resize(std::min(c.size(),std::size_t(zero_temperature_orders)));
      const double angle=pi/(c.size()+1),cot=1/std::tan(angle);
      for(std::size_t m=1;m<c.size();++m)
        c[m]*=((c.size()-m+1)*std::cos(m*angle)+std::sin(m*angle)*cot)/(c.size()+1);
      return c;
    }
    const std::size_t check_samples=2*samples;
    std::vector<std::complex<double>> values(2*check_samples);
    values[0]=2*check_samples*c[0];
    for(std::size_t m=1;m<c.size();++m) {
      values[m]=double(check_samples)*c[m]*std::polar(1.0,pi*m/(2*check_samples));
      values[2*check_samples-m]=std::conj(values[m]);
    }
    fft(values,true);
    double error=0,scale=0;
    for(std::size_t j=0;j<check_samples;++j) {
      const double exact=function(node_energy(j,check_samples,center,half));
      scale=std::max(scale,std::abs(exact));error=std::max(error,std::abs(values[j].real()-exact));
    }
    // A cold carrier peak may lie entirely between coarse DCT nodes.
    // Refine before accepting a filter that vanishes in floating point.
    if(scale==0) {
      if(samples==limit)throw std::runtime_error("KPM occupation filter is unresolved or below the floating-point range.");
      continue;
    }
    const double tolerance=256*std::numeric_limits<double>::epsilon()*scale;
    double tail=0;
    for(std::size_t m=c.size()-std::min<std::size_t>(64,c.size());m<c.size();++m)tail+=std::abs(c[m]);
    if(error<=tolerance && tail<=tolerance) {
      // |T_m(x)|<=1 on the full scaled interval. Spend only the remaining
      // error budget on trimming the FFT roundoff tail before sparse solves.
      const double budget=std::min(tolerance/2,tolerance-error);
      double discarded=0;
      while(c.size()>1 && discarded+std::abs(c.back())<=budget) {
        discarded+=std::abs(c.back());c.pop_back();
      }
      return c;
    }
  }
  throw std::runtime_error("KPM optical occupation filter did not converge: temperature or the valence/conduction separation is too small for double-precision polynomial filtering.");
}
}
// Forward and reverse are the two directions of the same interband pair.
// Apply amplitudes to vectors. The trace contains the squared amplitudes.
enum class OpticalWeight { bare, forward, reverse };
inline double transition_occupation(const OpticalOptions& o,OpticalWeight kind,bool initial,double energy)
{
  if(kind==OpticalWeight::bare)return 1;
  // Forward uses f_v and 1-f_c, reverse uses 1-f_v and f_c.
  // f(-E,-mu) evaluates 1-f without cancellation in a full band.
  const double mu=initial?o.mu_v:o.mu_c;
  const double sign=initial!=(kind==OpticalWeight::reverse)?1.0:-1.0;
  return occupation_detail::fermi(sign*energy,sign*mu,o.temperature);
}
struct OccupationFilters {
  std::vector<double> initial,final;
};
inline OccupationFilters optical_filters(const OpticalOptions& o,double center,double half,OpticalWeight kind)
{
  const bool bare=kind==OpticalWeight::bare;
  const double gap=o.conduction[0]-o.valence[1];
  const auto amplitude=[&](double energy,bool initial){
    const double distance=initial?o.conduction[0]-energy:energy-o.valence[1];
    // Touching windows have a sharp band boundary. Assign equality to VB.
    const double band=gap>0 ? occupation_detail::band_step(distance/gap) :
        double(initial?distance>=0:distance>0);
    return band==0?0.0:band*std::sqrt(transition_occupation(o,kind,initial,energy));
  };
  const int sharp=std::min(occupation_filter_max_orders,std::max(256,2*o.moments));
  const auto filter=[&](bool initial) -> std::vector<double> {
    const double lower=initial?center-half:std::max(center-half,o.valence[1]);
    const double upper=initial?std::min(center+half,o.conduction[0]):center+half;
    if(lower>upper)return {0};
    const double mu=initial?o.mu_v:o.mu_c;
    if(!bare && o.temperature==0) {
      const bool electrons=initial!=(kind==OpticalWeight::reverse);
      if(electrons?mu<lower:mu>upper)return {0};
    }
    const auto value=[&](double e){return amplitude(e,initial);};
    // Only a step inside the support of this band needs Jackson damping.
    // A filled/empty side remains a smooth band filter at zero temperature.
    const bool step=!bare && o.temperature==0 && mu>center-half && mu<center+half &&
        (initial?mu<o.conduction[0]:mu>o.valence[1]);
    return occupation_detail::approximate(value,center,half,gap==0 || step ? sharp:0);
  };
  auto initial=filter(true);
  if(bare && gap>0) {
    auto final=initial;
    final[0]=1-final[0];
    for(std::size_t i=1;i<final.size();++i)final[i]=-final[i];
    return {std::move(initial),std::move(final)};
  }
  return {std::move(initial),filter(false)};
}
}
#endif
