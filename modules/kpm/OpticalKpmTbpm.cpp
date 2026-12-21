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
 * \file OpticalKpmTbpm.cpp
 * \brief CPU bridge for time-propagation optical calculations.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "KpmTbpmCore.h"
#include "KpmOccupation.h"
#include "KpmTiming.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef KPM_WITH_CUDA
extern "C" int kpm_tbpm_cuda(int,const kpm::OpticalBatchRecord*,const kpm::TbpmData*,
    int,double,void*,double*,char*,int);
#endif
namespace {
using Z=std::complex<double>;
struct CpuOps {
  using Value=Z;
  int n;
  const kpm::OpticalBatchRecord& record;
  bool parallel;
  template<class Function> void each(std::size_t count,const Function& f) {
    if(parallel) {
#pragma omp for schedule(static)
      for(std::size_t i=0;i<count;++i)f(i);
    }else for(std::size_t i=0;i<count;++i)f(i);
  }
  void zero(std::size_t count,Z* y){each(count,[&](std::size_t i){y[i]=0;});}
  void copy(std::size_t count,const Z* x,Z* y){each(count,[&](std::size_t i){y[i]=x[i];});}
  void recur(bool momentum,std::size_t count,const Z* x,const Z* previous,Z* y,
      double a,double b,const Z* source,double c) {
    const auto *r=momentum?record.pr:record.hr,*col=momentum?record.pc:record.hc;
    const auto* v=static_cast<const Z*>(momentum?record.pv:record.hv);
    each(count,[&](std::size_t i){
      const auto row=i%std::size_t(n),base=i-row;
      Z sum=0;
      for(int k=r[row]-1;k<r[row+1]-1;++k)sum+=v[k]*x[base+col[k]-1];
      y[i]=a*sum+(b!=0?b*previous[i]:Z(0))+(source?c*source[i]:Z(0));
    });
  }
  void combine(std::size_t count,std::size_t leg_size,const Z* x,Z* y,Z coefficient,bool first) {
    each(count,[&](std::size_t i){
      const auto c=i>=2*leg_size?std::conj(coefficient):coefficient;
      if(first)y[i]=c*x[i];else y[i]+=c*x[i];
    });
  }
  void mass(int dimension,int batch,const Z* x,double* out) {
    each(batch,[&](std::size_t r){
      double sum=0;for(int i=0;i<dimension;++i)sum+=std::norm(x[r*dimension+i]);out[r]=sum;
    });
  }
  void measure(int batch,int steps,int time,const Z* states,Z* correlation,const double* masses) {
    const auto leg_size=std::size_t(n)*batch;
    const auto* rows=record.pr;const auto* cols=record.pc;const auto* p=static_cast<const Z*>(record.pv);
    each(batch,[&](std::size_t r){
      Z forward=0,backward=0;
      if(time==0){correlation[r*steps]=masses[r];return;}
      for(int i=0;i<n;++i) {
        Z vp=0,vm=0;
        for(int k=rows[i]-1;k<rows[i+1]-1;++k) {
          vp+=p[k]*states[leg_size+r*n+cols[k]-1];
          vm+=p[k]*states[3*leg_size+r*n+cols[k]-1];
        }
        forward+=std::conj(states[r*n+i])*vp;
        backward+=std::conj(states[2*leg_size+r*n+i])*vm;
      }
      // Both time directions are needed to retain real spectral weights for a
      // finite stochastic trace. C(-t)=conj(C(t)) holds only after trace averaging.
      correlation[r*steps+time]=0.5*(forward+std::conj(backward));
    });
  }
  void norms(int batch,const Z* states,double* result,bool check) {
    each(4*batch,[&](std::size_t r){
      double sum=0;for(int i=0;i<n;++i)sum+=std::norm(states[r*n+i]);
      if(!check)result[r]=sum;
      else if(!std::isfinite(sum) || std::abs(sum-result[r])>1e-7*std::max(result[r],1e-300))
        result[r]=-1; // Checked outside the OpenMP region.
    });
  }
};
void cpu(int n,const kpm::OpticalBatchRecord& record,const kpm::TbpmData& d,
    int probes,double workspace,std::vector<Z>& fft,double& trace_mass) {
  kpm::PhaseTimer whole(kpm::OpticalCpu),vectors(kpm::OpticalCpuVectors),propagation(kpm::TbpmPropagation);
  const double fixed=32.0*d.fft_size;
  const double per_probe=16.0*(26.0*n+d.steps)+40;
  const double available=0.8*workspace*1048576-fixed;
  if(available<per_probe)throw std::runtime_error("TBPM CPU workspace cannot hold one probe and the Fourier grid.");
  const int capacity=int(std::min(double(probes),std::floor(available/per_probe)));
  const auto stride=std::size_t(n)*capacity;
  std::vector<Z> work(25*stride),seeds(stride),correlation(std::size_t(capacity)*d.steps);
  std::vector<double> mass(capacity),norms(std::size_t(4)*capacity);
  std::uint64_t state=std::uint64_t(record.seed);if(!state)state=1;
  const Z phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
  for(int first=0;first<probes;first+=capacity) {
    const int batch=std::min(capacity,probes-first);
    const auto count=std::size_t(n)*batch;
    for(std::size_t i=0;i<count;++i){state^=state<<13;state^=state>>7;state^=state<<17;seeds[i]=phases[state>>62];}
    const auto run=[&](CpuOps& ops,int b,const Z* start,Z* values,Z* corr,double* masses,double* norm) {
      const auto length=std::size_t(n)*b;
      auto *recurrence=values+4*length,*scratch=values+20*length;
      kpm::tbpm_detail::initialize(ops,n,b,record,d,start,values,scratch,masses);
      ops.norms(b,values,norm,false);
      for(int t=0;t<d.steps;++t) {
        ops.measure(b,d.steps,t,values,corr,masses);
        if(t+1<d.steps)kpm::tbpm_detail::step(ops,length,d,values,recurrence);
      }
      ops.norms(b,values,norm,true);
    };
    if(n<1024) {
#pragma omp parallel for schedule(static)
      for(int r=0;r<batch;++r) {
        CpuOps ops{n,record,false};
        run(ops,1,seeds.data()+std::size_t(r)*n,work.data()+std::size_t(r)*25*n,
            correlation.data()+std::size_t(r)*d.steps,mass.data()+r,norms.data()+4*r);
      }
    }else {
#pragma omp parallel
      {
        CpuOps ops{n,record,true};
        run(ops,batch,seeds.data(),work.data(),correlation.data(),mass.data(),norms.data());
      }
    }
    for(int r=0;r<4*batch;++r)if(norms[r]<0)
      throw std::runtime_error("TBPM propagator failed the endpoint norm check; check spectral bounds/time step.");
    for(int r=0;r<batch;++r) {
      trace_mass+=mass[r];
      for(int t=0;t<d.steps;++t)fft[t]+=correlation[std::size_t(r)*d.steps+t];
    }
  }
  vectors.stop();propagation.stop();
  kpm::PhaseTimer fourier(kpm::TbpmFourier);
  for(int t=0;t<d.steps;++t) {
    const double u=d.sigma*d.dt*t;
    fft[t]*=std::exp(-0.5*u*u);
    if(t)fft[d.fft_size-t]=std::conj(fft[t]);
  }
  kpm::occupation_detail::fft(fft,true);
  for(auto& x:fft)x*=double(d.fft_size); // Match cuFFT's unnormalized inverse.
}
}
extern "C" int kpm_tbpm_record(int n,const kpm::OpticalBatchRecord* record,const kpm::TbpmData* plan,
    int probes,int gpu,double workspace,int photons,double low,double high,double* output,char* error,int error_size) {
  try {
    if(!record || !plan || !output || n<1 || probes<1 || photons<2 || record->ni<1 || record->nf<1 ||
        plan->orders<2 || plan->window_orders<1 || plan->steps<2 || plan->fft_size<2LL*plan->steps ||
        (plan->fft_size&(plan->fft_size-1))!=0 || !plan->propagation ||
        !plan->initial_window || !plan->final_window || !record->initial || !record->final ||
        !std::isfinite(plan->dt) || !(plan->dt>0) || !std::isfinite(plan->sigma) || !(plan->sigma>0) ||
        !(workspace>0) || !std::isfinite(workspace) || !std::isfinite(low) || !std::isfinite(high) ||
        !(low>0) || !(high>low))
      throw std::runtime_error("Invalid TBPM record dimensions or workspace.");
    if(plan->initial_window[0]==0 || plan->final_window[0]==0) {
      std::fill(output,output+std::size_t(photons)+1,0);return 0;
    }
    std::vector<Z> fft(plan->fft_size);
    double mass=0;
    if(gpu) {
#ifdef KPM_WITH_CUDA
      if(kpm_tbpm_cuda(n,record,plan,probes,workspace,fft.data(),&mass,error,error_size))return 1;
#else
      throw std::runtime_error("TBPM GPU backend requires a CUDA-enabled KPM build.");
#endif
    }else cpu(n,*record,*plan,probes,workspace,fft,mass);
    // tau=t/hbar in eV^-1: delta(E)=integral d(tau) exp(i E tau)/(2*pi).
    const double factor=plan->dt/(2*kpm::occupation_detail::pi*probes);
    const double spacing=2*kpm::occupation_detail::pi/(plan->fft_size*plan->dt);
    output[0]=mass/probes;
    for(int i=0;i<photons;++i) {
      const double energy=low+double(i)/(photons-1)*(high-low),position=energy/spacing;
      // Use the entire positive period, including requested energies above
      // Nyquist only if they cannot alias. Reject instead of wrapping.
      if(position>=plan->fft_size/2-1)
        throw std::runtime_error("TBPM photon window exceeds the time grid Nyquist limit.");
      const auto index=std::size_t(position);
      const double fraction=position-double(index);
      output[i+1]=factor*((1-fraction)*fft[index].real()+fraction*fft[index+1].real());
      if(!std::isfinite(output[i+1]))throw std::runtime_error("Non-finite TBPM Fourier spectrum.");
    }
    if(!std::isfinite(output[0]))throw std::runtime_error("Non-finite TBPM trace mass.");
    return 0;
  }catch(const std::exception& e){if(error && error_size>0)std::snprintf(error,error_size,"%s",e.what());return 1;}
}
