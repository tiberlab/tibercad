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
 * \file OpticalKpmBatch.cpp
 * \brief Batched CPU optical moment recurrences.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "KpmOpticalBatch.h"
#include "KpmTiming.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <numeric>
#include <new>
#include <type_traits>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
extern "C" int kpm_optical_cpu_probe(int,const int*,const int*,const void*,
    const int*,const int*,const void*,int,int,int,int,const double*,int,const double*,
    const void*,void*,void*,double*);
extern "C" int kpm_optical_cpu_block(int,const int*,const int*,const void*,
    const int*,const int*,const void*,int,int,int,int,const double*,int,const double*,
    const void*,void*,void*,double*);
extern "C" int kpm_optical_cpu_contract(int,int,int,double,const void*,const void*,double*);
namespace {
using Z=std::complex<double>;
int cpu_threads() {
#ifdef _OPENMP
  return std::max(1,omp_get_max_threads());
#else
  return 1;
#endif
}
double batch_bytes(int n,int m,int r,int cap) {
  // Eight live/source vectors per probe conservatively cover recurrence
  // workers, even when only a subset of the probe tasks runs at once.
  return sizeof(Z)*double(n)*r*cap*(2.0*m+9)+
      double(cap)*r*(sizeof(double)+sizeof(int))+double(cap)*(3*sizeof(int)+sizeof(double));
}
// Construct on worker-owned pages rather than first-touching a large
// history on the provider thread. No raw unconstructed complex is accessed.
class History {
  std::allocator<Z> allocator;
  Z* values=nullptr;
  std::size_t count=0;
 public:
  explicit History(std::size_t size):count(size) {
    if(!count)return;
    values=allocator.allocate(count);
#pragma omp parallel for schedule(static)
    for(std::size_t i=0;i<count;++i)::new(static_cast<void*>(values+i)) Z;
  }
  ~History() {
    static_assert(std::is_trivially_destructible<Z>::value,"History requires trivial complex destruction");
    if(values)allocator.deallocate(values,count);
  }
  History(const History&)=delete;
  Z* data(){return values;}
  std::size_t size()const{return count;}
  Z& operator[](std::size_t index){return values[index];}
};
struct Buffers {
  int n,m,r,capacity;bool fast;
  std::vector<Z> starts;
  History left,right;
  std::vector<double> mass;
  std::vector<int> status,order,inverse;
  Buffers(int dim,int count,int probes,int cap,bool photon)
      :n(dim),m(count),r(probes),capacity(cap),fast(photon),
       starts(std::size_t(n)*r*cap),left(std::size_t(n)*r*cap*m),
       right(left.size()),mass(std::size_t(r)*cap),status(mass.size()),
       order(cap),inverse(cap) {}
  bool matches(int dim,int count,int probes,int cap,bool photon)const {
    return n==dim && m==count && r==probes && capacity==cap && fast==photon;
  }
};
// Integer classification avoids changing floating-point state or using fast
// math. memcpy preserves aliasing rules and allows vectorized binary64 loads.
// Other double representations retain the standard classifier.
inline unsigned non_finite(const double& value) {
  if(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t) &&
      std::numeric_limits<double>::digits==53 && std::numeric_limits<double>::max_exponent==1024) {
    std::uint64_t bits=0;
    std::memcpy(&bits,&value,std::min(sizeof(bits),sizeof(value)));
    const std::uint64_t exponent=UINT64_C(0x7ff0000000000000);
    return (bits&exponent)==exponent;
  }
  return !std::isfinite(value);
}
thread_local std::unique_ptr<Buffers> storage;
}
extern "C" int kpm_optical_cpu_validate_history(std::size_t count,const void* left,const void* right) {
  if(!count)return 0;
  if(!left || !right || count>std::numeric_limits<std::size_t>::max()/(2*sizeof(double)) ||
      count>std::uint64_t(std::numeric_limits<long long>::max()/2))return 1;
  kpm::PhaseTimer cpu(kpm::OpticalCpu),validation(kpm::OpticalCpuValidation);
  (void)cpu;(void)validation;
  const auto* a=reinterpret_cast<const double*>(left);
  const auto* b=reinterpret_cast<const double*>(right);
  unsigned invalid=0;
#pragma omp parallel for simd schedule(static) reduction(|:invalid) if(count>=32768)
  for(std::size_t i=0;i<2*count;++i)
    invalid|=non_finite(a[i])|non_finite(b[i]);
  kpm_profile_count(kpm::OpticalCpuHistoryValues,static_cast<long long>(2*count));
  return invalid?3:0;
}
extern "C" int kpm_optical_cpu_batch_capacity(int n,int m,int r,double workspace_mb,int fast,int weights) {
  if(fast<0 || fast>3)return 1;
  if(n<1 || m<2 || r<1 || !std::isfinite(workspace_mb) || workspace_mb<=0)return 1;
  const int workers=cpu_threads();
  auto desired=std::max(2LL,2*((static_cast<long long>(workers)+r-1)/r));
  if(!fast) {
    // A longer reduction amortizes repeatedly reading/writing a large M*M
    // output. This is a geometry target, always bounded by actual memory.
    const auto inner=std::min(static_cast<long long>(m),std::max(2048LL,128LL*workers));
    const auto rows=2LL*n*r,per_weight=(inner+rows-1)/rows;
    desired=std::max(desired,per_weight*std::max(1,std::min(3,weights)));
  }
  const double budget=(fast?0.2:0.85)*workspace_mb*1048576.0;
  const auto max_blas=std::numeric_limits<int>::max()/2/n/r;
  if(max_blas<2 || budget<batch_bytes(n,m,r,2))return 1;
  int capacity=int(std::min({double(desired),double(max_blas),std::floor(budget/batch_bytes(n,m,r,1))}));
  if(fast==2 && n<8LL*workers) {
    // Histories are large and recurrence costs dominate short rows. Do not
    // enlarge them solely to satisfy a BLAS row target. Prefer complete CPU
    // waves, avoiding a nearly empty last wave (e.g. R not dividing threads).
    int best=capacity;
    long long best_waves=(1LL*capacity*r+workers-1)/workers;
    for(int candidate=2;candidate<capacity;++candidate) {
      if(1LL*candidate*r<workers && 1LL*capacity*r>=workers)continue;
      const long long waves=(1LL*candidate*r+workers-1)/workers;
      if(waves*best<best_waves*candidate || (waves*best==best_waves*candidate && candidate>best)) {
        best=candidate;best_waves=waves;
      }
    }
    capacity=best;
  }
  return capacity;
}
extern "C" void kpm_optical_cpu_batch_release(){storage.reset();}
extern "C" int kpm_optical_cpu_batch(int n,int m,int r,int capacity,int count,
    const kpm::OpticalBatchRecord* records,double workspace_mb,int photon,double* const* totals,
    kpm::OpticalCpuPrepare prepare,void* prepare_state,kpm::OpticalCpuConsumer consume,void* state,char* error,int error_size) {
  bool started=false;
  try {
    if(n<1 || m<2 || r<1 || capacity<2 || count<1 || count>capacity ||
        !records || !consume || capacity>std::numeric_limits<int>::max()/2/n/r)return 6;
    if(photon<0 || photon>3 || ((photon==2 || photon==3) && !prepare))return 6;
    const bool fast=photon!=0;
    if(!std::isfinite(workspace_mb) || workspace_mb<=0)return 6;
    if(batch_bytes(n,m,r,capacity)>(fast?0.2:0.85)*workspace_mb*1048576.0)return 6;
    for(int j=0;j<count;++j) {
      const auto& d=records[j];
      if(!d.hr || !d.hc || !d.hv || !d.pr || !d.pc || !d.pv || !d.initial || !d.final ||
          d.ni<1 || d.nf<1 || d.kind<0 || d.kind>=3 || !std::isfinite(d.factor) ||
          (!fast && (!totals || !totals[d.kind])))return 6;
    }
    if(!fast) {
      double scale=0;for(int j=0;j<count;++j)scale=std::max(scale,std::abs(records[j].factor));
      if(scale>0) {
        if(!std::isnormal(scale/r))return 6;
        for(int j=0;j<count;++j)if(records[j].factor!=0 &&
            !std::isnormal(records[j].factor/scale))return 6;
      }
    }
    if(storage && !storage->matches(n,m,r,capacity,fast))storage.reset();
    if(!storage)storage.reset(new Buffers(n,m,r,capacity,fast));
    auto& b=*storage;
    std::iota(b.order.begin(),b.order.begin()+count,0);
    if(!fast)std::stable_sort(b.order.begin(),b.order.begin()+count,[&](int a,int c){
      return records[a].kind<records[c].kind;
    });
    const auto stride=std::size_t(n)*r;
    const int tasks=count*r,pitch=int(stride)*count,workers=std::min(cpu_threads(),tasks);
    const Z phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    for(int slot=0;slot<count;++slot) {
      const int j=b.order[slot];b.inverse[j]=slot;
      std::uint64_t rng=static_cast<std::uint64_t>(records[j].seed);if(!rng)rng=1;
      for(std::size_t i=0;i<stride;++i) {
        rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;b.starts[std::size_t(slot)*stride+i]=phases[rng>>62];
      }
    }
    started=true; // No setup fallback after worker recurrences begin.
    {
      kpm::PhaseTimer cpu(kpm::OpticalCpu),vectors(kpm::OpticalCpuVectors);
      (void)cpu;(void)vectors;
      if(n>=8LL*cpu_threads()) {
        // Large rows retain CSR SpMM across probes and a full row team.
        // Records are staged sequentially, then contracted together.
        for(int slot=0;slot<count;++slot) {
          const auto& d=records[b.order[slot]];
          const auto offset=std::size_t(slot)*stride;
          const int status=kpm_optical_cpu_block(n,d.hr,d.hc,d.hv,d.pr,d.pc,d.pv,m,
              tasks,r,d.ni,d.initial,d.nf,d.final,
              b.starts.data()+std::size_t(slot)*stride,b.left.data()+offset,b.right.data()+offset,b.mass.data()+slot*r);
          std::fill(b.status.begin()+slot*r,b.status.begin()+(slot+1)*r,status);
        }
      }else {
#pragma omp parallel for schedule(dynamic,1) num_threads(workers)
        for(int task=0;task<tasks;++task) {
          const int slot=task/r;
          const auto& d=records[b.order[slot]];
          b.status[task]=kpm_optical_cpu_probe(n,d.hr,d.hc,d.hv,d.pr,d.pc,d.pv,m,
              tasks,task+1,d.ni,d.initial,d.nf,d.final,
              b.starts.data()+std::size_t(task)*n,b.left.data(),b.right.data(),&b.mass[task]);
        }
      }
    }
    if(std::any_of(b.status.begin(),b.status.begin()+tasks,[](int s){return s!=0;}))
      throw std::runtime_error("Cannot allocate optical CPU probe workspace");
    for(int task=0;task<tasks;++task)if(!std::isfinite(b.mass[task]))
      throw std::runtime_error("Non-finite optical CPU batch trace norm");
    // FastCheb validates its record view while preparing FFT input.
    // Two-energy moment/grid modes validate the complete batch here.
    if(photon!=1 && kpm_optical_cpu_validate_history(std::size_t(pitch)*m,b.left.data(),b.right.data()))
      throw std::runtime_error("Non-finite optical CPU recurrence history");
    if(fast && prepare)prepare(count,int(stride),b.left.data(),b.right.data(),prepare_state);
    if(!fast) {
      kpm::PhaseTimer cpu(kpm::OpticalCpu),contract(kpm::OpticalCpuContract);
      (void)cpu;(void)contract;
      double scale=0;
      for(int j=0;j<count;++j)scale=std::max(scale,std::abs(records[j].factor));
      if(scale>0) {
        bool weighted=false;
        for(int slot=0;slot<count;++slot)weighted=weighted || records[b.order[slot]].factor!=scale;
        if(weighted) {
#pragma omp parallel for collapse(2) schedule(static) num_threads(workers)
          for(int order=0;order<m;++order)for(int slot=0;slot<count;++slot) {
            const double ratio=records[b.order[slot]].factor/scale;
            if(ratio!=1) {
              auto* column=b.left.data()+std::size_t(order)*pitch+std::size_t(slot)*stride;
#pragma omp simd
              for(std::size_t row=0;row<stride;++row)column[row]*=ratio;
            }
          }
        }
        // Stacking record rows gives sum_j L_j^T R_j; it introduces no
        // products between different records. Only the reduction order changes.
        for(int first=0;first<count;) {
          int end=first+1;const int kind=records[b.order[first]].kind;
          while(end<count && records[b.order[end]].kind==kind)++end;
          double mass=0;
          for(int slot=first;slot<end;++slot)for(int probe=0;probe<r;++probe)
            mass+=records[b.order[slot]].factor*(b.mass[slot*r+probe]/r);
          auto* target=totals[kind];const double old_mass=target[0];
          const int status=kpm_optical_cpu_contract(2*int(stride)*(end-first),2*pitch,m,scale/r,
              b.left.data()+std::size_t(first)*stride,b.right.data()+std::size_t(first)*stride,target);
          if(status || !std::isfinite(target[0]))throw std::runtime_error("Non-finite grouped CPU optical moments");
          target[0]=old_mass+mass;
          if(!std::isfinite(target[0]))throw std::runtime_error("Non-finite grouped CPU trace mass");
          kpm_profile_count(kpm::OpticalCpuContractionGroups,1);
          first=end;
        }
      }
      kpm_profile_count(kpm::OpticalCpuReducedRecords,count);
    }
    // Callbacks stay on the provider/root thread, in original record order.
    for(int j=0;j<count;++j) {
      const int slot=b.inverse[j];double mass=0;
      for(int probe=0;probe<r;++probe)mass+=b.mass[slot*r+probe];
      if(!std::isfinite(mass))throw std::runtime_error("Non-finite optical CPU batch mass sum");
      const auto offset=std::size_t(slot)*stride;
      consume(j,mass,fast?b.left.data()+offset:nullptr,fast?b.right.data()+offset:nullptr,state);
    }
    kpm_profile_count(kpm::OpticalCpuRecordBatches,1);
    kpm_profile_count(kpm::OpticalCpuBatchedRecords,count);
    kpm_profile_max(kpm::OpticalCpuProbeWorkers,n>=8LL*cpu_threads()?cpu_threads():workers);
    return 0;
  }catch(const std::exception& e) {
    std::snprintf(error,error_size,"KPM optical CPU batch: %s",e.what());return started?4:6;
  }
}
