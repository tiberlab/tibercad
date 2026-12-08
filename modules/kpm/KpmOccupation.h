/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_OCCUPATION_H
#define TC_KPM_OCCUPATION_H
#include "KpmOptics.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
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
    if(scale==0)return {0};
    const double tolerance=256*std::numeric_limits<double>::epsilon()*scale;
    double tail=0;
    for(std::size_t m=c.size()-std::min<std::size_t>(64,c.size());m<c.size();++m)tail+=std::abs(c[m]);
    if(error<=tolerance && tail<=tolerance) {
      double discarded=0;
      while(c.size()>1 && discarded+std::abs(c.back())<=tolerance/64) {
        discarded+=std::abs(c.back());c.pop_back();
      }
      return c;
    }
  }
  throw std::runtime_error("KPM emission occupation filter did not converge: temperature or the valence/conduction separation is too small for double-precision polynomial filtering.");
}
}
struct OccupationFilters {
  std::vector<double> sqrt_hole,sqrt_electron;
};
inline OccupationFilters emission_filters(const OpticalOptions& o,double center,double half)
{
  if(o.ground_state)return {{0},{0}};
  if(o.temperature==0 && (o.mu_c<=o.conduction[0] || o.mu_v>=o.valence[1]))return {{0},{0}};
  const double gap=o.conduction[0]-o.valence[1];
  if(gap<=0)throw std::runtime_error("KPM spontaneous emission requires separated valence/conduction windows.");
  const auto hole=[&](double energy){
    const double band=occupation_detail::band_step((o.conduction[0]-energy)/gap);
    return band*std::sqrt(occupation_detail::fermi(-energy,-o.mu_v,o.temperature));
  };
  const auto electron=[&](double energy){
    return occupation_detail::band_step((energy-o.valence[1])/gap)*
        std::sqrt(occupation_detail::fermi(energy,o.mu_c,o.temperature));
  };
  const int zero_orders=o.temperature==0?std::min(occupation_filter_max_orders,std::max(256,2*o.moments)):0;
  return {occupation_detail::approximate(hole,center,half,zero_orders),
      occupation_detail::approximate(electron,center,half,zero_orders)};
}
}
#endif
