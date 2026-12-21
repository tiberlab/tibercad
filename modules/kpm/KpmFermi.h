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
 * \file KpmFermi.h
 * \brief Stochastic charge-neutrality estimates of the Fermi level.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_FERMI_H
#define TC_KPM_FERMI_H
#include "KpmOptics.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace kpm {
struct CarrierNode {
  double energy,log_weight;
  int band,probe; // band 0: VB holes; band 1: CB electrons
};
inline double log_add(double a,double b)
{
  if(a==-std::numeric_limits<double>::infinity())return b;
  if(b==-std::numeric_limits<double>::infinity())return a;
  const double hi=std::max(a,b);return hi+std::log1p(std::exp(std::min(a,b)-hi));
}
inline double log_fermi(double energy,double mu,double thermal)
{
  const double x=(energy-mu)/thermal;
  return -std::max(x,0.0)-std::log1p(std::exp(-std::abs(x)));
}
struct CarrierSolution {
  double mu=0,log_n=0,log_p=0;
};
inline CarrierSolution carrier_population(const std::vector<CarrierNode>& nodes,double mu,double thermal)
{
  CarrierSolution out{mu,-std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()};
  double maximum[2]={out.log_p,out.log_n};
  long double sum[2]={0,0};
  for(const auto& node:nodes) {
    const double value=node.log_weight+(node.band==1?log_fermi(node.energy,mu,thermal):log_fermi(-node.energy,-mu,thermal));
    if(value==-std::numeric_limits<double>::infinity())continue;
    const int band=node.band;
    if(value>maximum[band]) {
      sum[band]=sum[band]*std::exp(maximum[band]-value)+1;
      maximum[band]=value;
    }else sum[band]+=std::exp(value-maximum[band]);
  }
  // Only two logarithms per population evaluation, rather than one per node.
  // Extended accumulation avoids loss of small weights on dense k-grids.
  if(sum[0]>0)out.log_p=maximum[0]+std::log(static_cast<double>(sum[0]));
  if(sum[1]>0)out.log_n=maximum[1]+std::log(static_cast<double>(sum[1]));
  return out;
}
inline CarrierSolution neutral_fermi(const std::vector<CarrierNode>& nodes,const OpticalOptions& o)
{
  const double thermal=8.617333262145e-5*o.temperature;
  if(nodes.empty() || thermal<=0)throw std::runtime_error("Invalid carrier quadrature or temperature.");
  double lo=nodes.front().energy,hi=lo;
  for(const auto& node:nodes){lo=std::min(lo,node.energy);hi=std::max(hi,node.energy);}
  const double margin=std::max(1.0,64*thermal);lo-=margin;hi+=margin;
  const auto balance=[&](const CarrierSolution& pop){
    if(!std::isfinite(pop.log_n) || !std::isfinite(pop.log_p))
      throw std::runtime_error("Carrier quadrature does not resolve both VB and CB populations.");
    if(o.ionized_doping>0)return pop.log_n-log_add(pop.log_p,std::log(o.ionized_doping));
    if(o.ionized_doping<0)return log_add(pop.log_n,std::log(-o.ionized_doping))-pop.log_p;
    return pop.log_n-pop.log_p;
  };
  if(balance(carrier_population(nodes,lo,thermal))>=0 || balance(carrier_population(nodes,hi,thermal))<=0)
    throw std::runtime_error("Cannot bracket charge neutrality; ionized_doping may exceed the available band states.");
  const double tolerance=std::log1p(o.density_tolerance);
  for(int iteration=0;iteration<200;++iteration) {
    const auto pop=carrier_population(nodes,0.5*lo+0.5*hi,thermal);
    const double residual=balance(pop);
    if(hi-lo<=o.fermi_tolerance && std::abs(residual)<=tolerance)return pop;
    if(pop.mu==lo || pop.mu==hi)break;
    if(residual>0)hi=pop.mu;else lo=pop.mu;
  }
  throw std::runtime_error("Automatic Fermi charge-neutrality solve did not converge.");
}
inline double carrier_sampling_error(const std::vector<CarrierNode>& nodes,const CarrierSolution& solution,int probes,double thermal)
{
  if(probes<2)return std::numeric_limits<double>::quiet_NaN();
  const double scale=std::max(solution.log_n,solution.log_p);
  std::vector<double> balance(probes,0);
  double derivative=0;
  for(const auto& node:nodes) {
    const double logf=node.band==1?log_fermi(node.energy,solution.mu,thermal):log_fermi(-node.energy,-solution.mu,thermal);
    const double value=std::exp(node.log_weight+logf-scale);
    balance[node.probe]+=(node.band==1?1:-1)*probes*value;
    derivative+=value*(-std::expm1(logf))/thermal;
  }
  double mean=0;for(double value:balance)mean+=value/probes;
  double variance=0;for(double value:balance)variance+=(value-mean)*(value-mean)/(double(probes)*(probes-1));
  return derivative>0?std::sqrt(variance)/derivative:std::numeric_limits<double>::quiet_NaN();
}
}
#endif
