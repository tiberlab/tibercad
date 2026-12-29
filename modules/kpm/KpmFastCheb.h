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
 * \file KpmFastCheb.h
 * \brief FastCheb photon-energy contraction and transforms.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_FAST_CHEB_H
#define TC_KPM_FAST_CHEB_H
#include "KpmOccupation.h"
#include "KpmFastChebData.h"
#include "KpmTiming.h"
#include <array>
#include <cstddef>
#include <iterator>
#include <new>
#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" void kpm_fastcheb_project_ld(int rows,int leading,int orders,int bins,
    const void* coefficients,const double* basis,void* result);
extern "C" void kpm_fastcheb_project(int rows,int orders,int bins,
    const void* coefficients,const double* basis,void* result);
namespace kpm {
// Finite-frequency extension of the vector-first contraction in
// Gimenez de Castro et al., PRL 132, 076302 (2024). The paper treats DC.
// This implementation retains the same finite-M Jackson polynomial and
// population filters as two_energy, but uses a distinct energy quadrature:
// exact bin integrals of each vector, represented by constant bin averages.
// Their continuous cross-correlation is evaluated by zero-padded FFTs.
// It converges to the same spectral integral as bin widths tend to zero;
// it is NOT identical to two_energy's bilinear quadrature at finite bin width.
class FastCheb {
  using Z=std::complex<double>;
  static constexpr double pi=occupation_detail::pi;
  static constexpr int stencil=fastcheb_stencil,rows_per_block=8;
  using Node=FastChebNode;
  struct Grid {
    double origin=0,end=0,tail=0;
    int full=0;
    std::vector<Node> edges;
    std::vector<double> tail_basis;
    int bins() const {return full+(tail>0);}
  };
  // Reusable radix-2 plans: no trigonometry, allocation or twiddle
  // recurrence in the hot FFT loop. Both signs share the same root table.
  struct FftPlan {
    std::size_t n=1;
    std::vector<std::size_t> reverse;
    std::vector<Z> roots;
    void reset(std::size_t size) {
      n=size;reverse.resize(n);roots.resize(n-1);
      for(std::size_t i=1;i<n;++i)
        reverse[i]=(reverse[i>>1]>>1)|((i&1)?n>>1:0);
      for(std::size_t length=2;length<=n;length*=2) {
        const auto half=length/2;
        for(std::size_t j=0;j<half;++j)
          roots[half-1+j]=std::polar(1.0,2*pi*double(j)/double(length));
      }
    }
    void apply(std::vector<Z>& data,bool inverse) const {
      for(std::size_t i=1;i<n;++i)if(i<reverse[i])std::swap(data[i],data[reverse[i]]);
      for(std::size_t length=2;length<=n;length*=2) {
        const auto half=length/2;
        const Z* twiddle=roots.data()+half-1;
        const double sign=inverse?1.0:-1.0;
        for(std::size_t first=0;first<n;first+=length) {
          Z* lo=data.data()+first;Z* hi=lo+half;
#pragma omp simd
          for(std::size_t j=0;j<half;++j) {
            const double ar=lo[j].real(),ai=lo[j].imag();
            const double br=hi[j].real(),bi=hi[j].imag();
            const double wr=twiddle[j].real(),wi=sign*twiddle[j].imag();
            const double re=wr*br-wi*bi,im=wr*bi+wi*br;
            lo[j]=Z(ar+re,ai+im);hi[j]=Z(ar-re,ai-im);
          }
        }
      }
      if(inverse) {
        const double scale=1.0/double(n);
#pragma omp simd
        for(std::size_t i=0;i<n;++i)data[i]*=scale;
      }
    }
  };
  struct Worker {
    std::vector<Z> oscillatory,left,right,product,left_coeff,right_coeff;
    std::vector<double> initial_tail,final_tail;
    double corner=0;
    bool invalid=false;
  };
  int orders_,threads_=1;
  double projection_limit_bytes_=0;
  bool gpu_=false,direct_bins_=false;
  FastChebData gpu_data_;
  double center_,half_,step_,photon_start_,photon_step_,workspace_bytes_;
  int photon_count_;
  std::size_t transform_=1,correlation_=1;
  Grid initial_,final_;
  std::vector<double> jackson_;
  FftPlan angular_plan_,correlation_plan_;
  std::vector<Worker> workers_;
  std::vector<Z> total_,projected_left_,projected_right_;
  std::vector<double> initial_basis_,final_basis_;
  static std::size_t power_of_two(std::size_t n) {
    std::size_t p=1;
    while(p<n) {
      if(p>std::numeric_limits<std::size_t>::max()/2)
        throw std::runtime_error("FastCheb FFT size overflow.");
      p*=2;
    }
    return p;
  }
  Node node(double energy) const {
    Node v;
    v.theta=std::acos(std::clamp((energy-center_)/half_,-1.0,1.0));
    const double position=v.theta*(double(transform_)/(2*pi));
    const auto base=static_cast<long long>(std::floor(position))-stencil/2+1;
    v.first=static_cast<std::size_t>(base)&(transform_-1);
    // Barycentric interpolation on a uniform angular grid. With >=16M
    // Fourier samples, the 24-point interpolation remainder is below the
    // FFT roundoff scale for the retained trigonometric polynomial.
    double choose=1,sum=0;
    for(int j=0;j<stencil;++j) {
      const double distance=position-double(base+j);
      if(std::abs(distance)<8*std::numeric_limits<double>::epsilon()*std::max(1.0,std::abs(position))) {
        std::fill(std::begin(v.weights),std::end(v.weights),0);v.weights[j]=1;return v;
      }
      v.weights[j]=choose/distance;sum+=v.weights[j];
      choose*=-double(stencil-1-j)/(j+1);
    }
    for(auto& x:v.weights)x/=sum;
    return v;
  }
  Grid grid(const std::array<double,2>& window) const {
    Grid g;g.origin=window[0];g.end=window[1];
    const double ratio=(g.end-g.origin)/step_,nearest=std::round(ratio);
    if(!std::isfinite(ratio) || ratio>double(std::numeric_limits<int>::max()-2))
      throw std::runtime_error("FastCheb common energy grid is too large.");
    const bool integral=std::abs(ratio-nearest)<=64*std::numeric_limits<double>::epsilon()*std::max(1.0,ratio);
    g.full=static_cast<int>(integral?nearest:std::floor(ratio));
    if(!integral)g.tail=g.end-(g.origin+g.full*step_);
    if(g.full<1 || g.tail<0)throw std::runtime_error("Invalid FastCheb energy grid.");
    if((double(g.bins())+1)*sizeof(Node)>workspace_bytes_)
      throw std::runtime_error("FastCheb energy-node plan exceeds optics.workspace_mb.");
    g.edges.reserve(std::size_t(g.bins())+1);
    for(int j=0;j<=g.bins();++j)
      g.edges.push_back(node(j==g.bins()?g.end:g.origin+j*step_));
    return g;
  }
  std::vector<double> bin_basis(const Grid& g) const {
    std::vector<double> result(std::size_t(orders_)*g.bins());
    for(int j=0;j<g.bins();++j) {
      const double lo=g.edges[j].theta,hi=g.edges[j+1].theta;
      const double width=j==g.full && g.tail>0?g.tail:step_;
      auto* column=result.data()+std::size_t(j)*orders_;
      column[0]=(lo-hi)/(pi*width);
      for(int m=1;m<orders_;++m)
        column[m]=4*jackson_[m]*std::cos(m*(lo+hi)*0.5)*std::sin(m*(lo-hi)*0.5)/(pi*m*width);
    }
    return result;
  }
  Z value(const Node& n,const std::vector<Z>& oscillatory,Z constant) const {
    Z y=constant*n.theta;
    for(int j=0;j<stencil;++j)y+=n.weights[j]*oscillatory[(n.first+j)&(transform_-1)];
    return y;
  }
  void bins(const Z* coefficients,const Grid& g,Worker& w,std::vector<Z>& result) const {
    std::fill(w.oscillatory.begin(),w.oscillatory.end(),Z{});
    for(int m=1;m<orders_;++m) {
      const Z amplitude=Z(0,-double(transform_)*jackson_[m]/m)*coefficients[m];
      w.oscillatory[m]=amplitude;
      w.oscillatory[transform_-m]=-amplitude;
    }
    angular_plan_.apply(w.oscillatory,true);
    std::fill(result.begin(),result.end(),Z{});
    Z previous=value(g.edges.front(),w.oscillatory,Z{});
    for(int j=0;j<g.bins();++j) {
      const Z next=value(g.edges[j+1],w.oscillatory,Z{});
      if(j==g.full && g.tail>0) {
        // A very narrow partial bin can lose digits in two antiderivatives.
        // Its analytic difference-of-sines coefficients need only O(M) work.
        for(int m=0;m<orders_;++m)result[j]+=g.tail_basis[m]*coefficients[m];
      }else result[j]=(coefficients[0]*(g.edges[j].theta-g.edges[j+1].theta)+previous-next)/(pi*step_);
      previous=next;
    }
  }
public:
  FastCheb(const OpticalOptions& o,double center,double half,int max_rows,bool gpu=false)
    :orders_(o.moments),gpu_(gpu),center_(center),half_(half),
     step_(std::min((o.valence[1]-o.valence[0])/o.initial_bins,
                    (o.conduction[1]-o.conduction[0])/o.final_bins)),
     photon_start_(o.photon[0]),photon_step_((o.photon[1]-o.photon[0])/(o.photon_points-1)),
     workspace_bytes_(o.workspace_mb*1048576.0),
     photon_count_(o.photon_points) {
    if(!(step_>0) || !std::isfinite(step_) || !(half_>0) || !(photon_step_>0) || !std::isfinite(photon_step_))
      throw std::runtime_error("Invalid FastCheb spectral scale.");
    transform_=power_of_two(16*std::size_t(orders_));
    initial_=grid(o.valence);final_=grid(o.conduction);
    correlation_=power_of_two(std::size_t(initial_.bins())+final_.bins());
    // Each worker owns FFTs and a small transpose tile. Histories have their
    // own caller-owned (possibly mapped) storage. Limit FFT workers by budget.
    const double budget=o.workspace_mb*1048576.0;
    const double bins_sum=double(initial_.bins())+final_.bins();
    const double projection_bytes=bins_sum*(sizeof(double)*double(orders_)+(gpu_?0.0:sizeof(Z)*double(max_rows)));
    // Moderate grids can use analytic BLAS bin projection. GPU projected
    // vectors are batched on device; only CPU needs a full host output here.
    direct_bins_=orders_>=64 && bins_sum<=4096 && projection_bytes<=0.4*budget;
    const double angular_size=!gpu_ && !direct_bins_?double(transform_):0;
    const double fixed=sizeof(Z)*double(correlation_)+
        sizeof(Node)*double(initial_.edges.size()+final_.edges.size())+2.0*sizeof(double)*orders_+
        double(sizeof(Z)+sizeof(std::size_t))*(gpu_?0.0:double(correlation_)+angular_size)+
        (direct_bins_?projection_bytes:0.0);
    const double per_worker=sizeof(Z)*(angular_size+3*double(correlation_)+
        (direct_bins_?0.0:2.0*rows_per_block*orders_))+
        sizeof(double)*(double(initial_.full)+final_.full);
    gpu_data_.workspace_mb=o.workspace_mb;
    if(fixed+per_worker>budget)
      throw std::runtime_error("optics.workspace_mb cannot hold one FastCheb FFT worker; increase it.");
#ifdef _OPENMP
    threads_=omp_get_max_threads();
#endif
    threads_=std::max(1,std::min({threads_,1+(max_rows-1)/rows_per_block,
        static_cast<int>(std::min(double(threads_),std::floor((budget-fixed)/per_worker)))}));
    jackson_.resize(orders_,1);
    const double angle=pi/(orders_+1),cot=1/std::tan(angle);
    for(int m=1;m<orders_;++m)
      jackson_[m]=((orders_-m+1)*std::cos(m*angle)+std::sin(m*angle)*cot)/(orders_+1);
    if(gpu_)threads_=1;
    if(!gpu_ && direct_bins_) {
      const double vectors=sizeof(Z)*double(max_rows)*bins_sum;
      projection_limit_bytes_=std::max(vectors,budget-fixed+vectors-threads_*per_worker);
    }
    for(auto* g:{&initial_,&final_})if(g->tail>0) {
      g->tail_basis.resize(orders_);
      const double lo=g->edges[g->full].theta,hi=g->edges.back().theta;
      g->tail_basis[0]=(lo-hi)/(pi*g->tail);
      for(int m=1;m<orders_;++m)
        g->tail_basis[m]=4*jackson_[m]*std::cos(m*(lo+hi)*0.5)*std::sin(m*(lo-hi)*0.5)/(pi*m*g->tail);
    }
    if(!gpu_)correlation_plan_.reset(correlation_);
    if(!gpu_ && !direct_bins_)angular_plan_.reset(transform_);
    if(direct_bins_) {
      initial_basis_=bin_basis(initial_);final_basis_=bin_basis(final_);
      if(!gpu_) {
        projected_left_.resize(std::size_t(max_rows)*initial_.bins());
        projected_right_.resize(std::size_t(max_rows)*final_.bins());
      }
    }
    total_.resize(correlation_);
    workers_.resize(threads_);
    for(auto& w:workers_) {
      w.product.resize(correlation_);
      if(!gpu_) {
        w.left.resize(correlation_);w.right.resize(correlation_);
        if(!direct_bins_) {
          w.oscillatory.resize(transform_);
          w.left_coeff.resize(std::size_t(rows_per_block)*orders_);
          w.right_coeff.resize(std::size_t(rows_per_block)*orders_);
        }
      }
      w.initial_tail.resize(final_.full);w.final_tail.resize(initial_.full);
    }
  }
  double step() const {return step_;}
  int workers() const {return gpu_?0:threads_;}
  const char* projection() const {return gpu_?(direct_bins_?"cuBLAS bin integrals (cuFFT fallback)":"cuFFT"):
      (direct_bins_?"BLAS bin integrals":"planned FFT");}
  FastChebData* gpu_data(bool reset,bool download) {
    if(!gpu_)return nullptr;
    auto& d=gpu_data_;auto& w=workers_.front();
    d.orders=orders_;d.initial_full=initial_.full;d.final_full=final_.full;
    d.initial_bins=initial_.bins();d.final_bins=final_.bins();
    d.angular_size=transform_;d.correlation_size=correlation_;
    d.center=center_;d.half=half_;d.initial_origin=initial_.origin;d.initial_end=initial_.end;
    d.final_origin=final_.origin;d.final_end=final_.end;d.step=step_;
    d.initial_tail=initial_.tail;d.final_tail=final_.tail;
    d.initial_nodes=initial_.edges.data();d.final_nodes=final_.edges.data();d.jackson=jackson_.data();
    d.initial_tail_basis=initial_.tail_basis.data();d.final_tail_basis=final_.tail_basis.data();
    d.initial_bin_basis=direct_bins_?initial_basis_.data():nullptr;
    d.final_bin_basis=direct_bins_?final_basis_.data():nullptr;
    d.reset=reset;d.download=download;
    d.product=w.product.data();d.initial_edge=w.initial_tail.data();d.final_edge=w.final_tail.data();d.corner=&w.corner;
    return &d;
  }
  // Rows stack orbitals and probes, matching the interleaved histories used
  // by the two-energy DGEMM. No M*M object is formed.
  void reset() {
    for(auto& w:workers_) {
      std::fill(w.product.begin(),w.product.end(),Z{});
      std::fill(w.initial_tail.begin(),w.initial_tail.end(),0);
      std::fill(w.final_tail.begin(),w.final_tail.end(),0);w.corner=0;w.invalid=false;
    }
  }
  void ensure_projection(int rows) {
    if(sizeof(Z)*double(rows)*(double(initial_.bins())+final_.bins())>projection_limit_bytes_)
      throw std::runtime_error("FastCheb projected vectors exceed the CPU workspace.");
    const auto ni=std::size_t(rows)*initial_.bins(),nf=std::size_t(rows)*final_.bins();
    if(projected_left_.size()>=ni && projected_right_.size()>=nf)return;
    // No projected data need survive a resize between batches. Free first,
    // avoiding a transient old+new allocation near the workspace limit.
    std::vector<Z>().swap(projected_left_);std::vector<Z>().swap(projected_right_);
    projected_left_.resize(ni);projected_right_.resize(nf);
  }
  bool project_batch(int rows,const Z* left,const Z* right) {
    if(gpu_ || !direct_bins_ || rows<1 || rows>std::numeric_limits<int>::max()/2)return false;
    const double need=sizeof(Z)*double(rows)*(double(initial_.bins())+final_.bins());
    if(need>projection_limit_bytes_)return false;
    try {ensure_projection(rows);}
    catch(const std::bad_alloc&) {
      std::vector<Z>().swap(projected_left_);std::vector<Z>().swap(projected_right_);return false;
    }
    PhaseTimer projection(FastChebProjection);(void)projection;
    kpm_fastcheb_project(rows,orders_,initial_.bins(),left,initial_basis_.data(),projected_left_.data());
    kpm_fastcheb_project(rows,orders_,final_.bins(),right,final_basis_.data(),projected_right_.data());
    kpm_profile_count(FastChebCpuProjectionBatches,1);
    kpm_profile_count(FastChebCpuProjectionGemms,2);
    return true;
  }
  void add(int rows,const Z* left,const Z* right,int leading=0,int projection_pitch=0,int projection_offset=0) {
    if(!leading)leading=rows;
    if(leading<rows || rows<1 || leading>std::numeric_limits<int>::max()/2 || projection_pitch<0 ||
        (projection_pitch && (!direct_bins_ || projection_offset<0 || rows>projection_pitch-projection_offset)))
      throw std::runtime_error("Invalid FastCheb history/projection layout.");
    if(projection_pitch && (projected_left_.size()<std::size_t(projection_pitch)*initial_.bins() ||
        projected_right_.size()<std::size_t(projection_pitch)*final_.bins()))
      throw std::runtime_error("Incomplete FastCheb batch projection.");
    if(direct_bins_ && !projection_pitch) {
      PhaseTimer projection(FastChebProjection);(void)projection;
      ensure_projection(rows);
      kpm_fastcheb_project_ld(rows,leading,orders_,initial_.bins(),left,initial_basis_.data(),projected_left_.data());
      kpm_fastcheb_project_ld(rows,leading,orders_,final_.bins(),right,final_basis_.data(),projected_right_.data());
      kpm_profile_count(FastChebCpuProjectionGemms,2);
    }
    const int projected_leading=projection_pitch?projection_pitch:rows;
    const int projected_first=projection_pitch?projection_offset:0;
    const int blocks=1+(rows-1)/rows_per_block;
#pragma omp parallel for schedule(static) num_threads(threads_)
    for(int block=0;block<blocks;++block) {
      int id=0;
#ifdef _OPENMP
      id=omp_get_thread_num();
#endif
      auto& w=workers_[id];
      const int first=block*rows_per_block,count=std::min(rows_per_block,rows-first);
      // Transpose eight neighboring rows together, so a mapped history is
      // read in useful cache lines rather than one strided scalar at a time.
      for(int m=0;m<orders_;++m)for(int r=0;r<count;++r) {
        const Z a=left[std::size_t(m)*leading+first+r],b=right[std::size_t(m)*leading+first+r];
        if(!direct_bins_) {
          w.left_coeff[std::size_t(r)*orders_+m]=a;
          w.right_coeff[std::size_t(r)*orders_+m]=b;
        }
        if(!std::isfinite(a.real()) || !std::isfinite(a.imag()) ||
           !std::isfinite(b.real()) || !std::isfinite(b.imag()))w.invalid=true;
      }
      for(int r=0;r<count;++r) {
        if(direct_bins_) {
          std::fill(w.left.begin(),w.left.end(),Z{});
          std::fill(w.right.begin(),w.right.end(),Z{});
          for(int j=0;j<initial_.bins();++j)w.left[j]=projected_left_[std::size_t(j)*projected_leading+projected_first+first+r];
          for(int j=0;j<final_.bins();++j)w.right[j]=projected_right_[std::size_t(j)*projected_leading+projected_first+first+r];
        }else {
          bins(w.left_coeff.data()+std::size_t(r)*orders_,initial_,w,w.left);
          bins(w.right_coeff.data()+std::size_t(r)*orders_,final_,w,w.right);
        }
        if(initial_.tail>0) {
          const Z x=std::conj(w.left[initial_.full]);
          for(int j=0;j<final_.full;++j)w.initial_tail[j]+=std::real(x*w.right[j]);
        }
        if(final_.tail>0) {
          const Z y=w.right[final_.full];
          for(int i=0;i<initial_.full;++i)w.final_tail[i]+=std::real(std::conj(w.left[i])*y);
          if(initial_.tail>0)w.corner+=std::real(std::conj(w.left[initial_.full])*y);
        }
        // Partial last bins are integrated separately. Include them in no FFT.
        if(initial_.tail>0)w.left[initial_.full]=0;
        if(final_.tail>0)w.right[final_.full]=0;
        correlation_plan_.apply(w.left,false);correlation_plan_.apply(w.right,false);
        for(std::size_t j=0;j<correlation_;++j)w.product[j]+=std::conj(w.left[j])*w.right[j];
      }
    }
    for(const auto& w:workers_)if(w.invalid)throw std::runtime_error("Non-finite FastCheb recurrence history.");
  }
  std::vector<double> finish(double trace_mass,int probes) {
    std::fill(total_.begin(),total_.end(),Z{});
    std::vector<double> initial_tail(final_.full),final_tail(initial_.full);
    double corner=0;
    for(const auto& w:workers_) {
      for(std::size_t j=0;j<correlation_;++j)total_[j]+=w.product[j];
      for(int j=0;j<final_.full;++j)initial_tail[j]+=w.initial_tail[j];
      for(int i=0;i<initial_.full;++i)final_tail[i]+=w.final_tail[i];
      corner+=w.corner;
    }
    if(gpu_)occupation_detail::fft(total_,true);else correlation_plan_.apply(total_,true);
    // Exact overlap of any two constant bins. The ramp form permits all
    // partial-bin contributions on the requested photon grid in O(N_E+N_w).
    std::vector<long double> slope(photon_count_+1),intercept(photon_count_+1);
    const auto ramp=[&](double x,double weight) {
      const double coordinate=(x-photon_start_)/photon_step_;
      if(coordinate>=photon_count_-1)return;
      const int j=coordinate<0?0:static_cast<int>(std::floor(coordinate))+1;
      slope[j]+=weight;intercept[j]+=static_cast<long double>(weight)*(static_cast<long double>(photon_start_)-x);
    };
    const auto overlap=[&](double a,double b,double c,double d,double weight) {
      ramp(c-b,weight);ramp(c-a,-weight);ramp(d-b,-weight);ramp(d-a,weight);
    };
    const double ix=initial_.origin+initial_.full*step_,fy=final_.origin+final_.full*step_;
    if(initial_.tail>0)for(int j=0;j<final_.full;++j)
      overlap(ix,initial_.end,final_.origin+j*step_,final_.origin+(j+1)*step_,initial_tail[j]);
    if(final_.tail>0)for(int i=0;i<initial_.full;++i)
      overlap(initial_.origin+i*step_,initial_.origin+(i+1)*step_,fy,final_.end,final_tail[i]);
    if(initial_.tail>0 && final_.tail>0)overlap(ix,initial_.end,fy,final_.end,corner);
    const auto at=[&](long long k) {
      if(k<1-initial_.full || k>=final_.full)return 0.0;
      const auto j=k>=0?std::size_t(k):correlation_-std::size_t(-k);
      return total_[j].real();
    };
    std::vector<double> result(std::size_t(photon_count_)+1);
    result[0]=trace_mass/probes;
    long double a=0,b=0;
    for(int j=0;j<photon_count_;++j) {
      a+=slope[j];b+=intercept[j];
      const double photon=photon_start_+j*photon_step_;
      if(photon<=final_.origin-initial_.end || photon>=final_.end-initial_.origin)continue;
      const double x=(photon-(final_.origin-initial_.origin))/step_;
      // Clamp before integer conversion: photon windows may exceed all support.
      if(x<double(std::numeric_limits<long long>::min()/2) ||
         x>double(std::numeric_limits<long long>::max()/2))continue;
      const auto k=static_cast<long long>(std::floor(x));const double fraction=x-double(k);
      result[j+1]=(step_*((1-fraction)*at(k)+fraction*at(k+1))+a*(static_cast<long double>(j)*photon_step_)+b)/probes;
    }
    for(double x:result)if(!std::isfinite(x))throw std::runtime_error("Non-finite FastCheb photon contraction.");
    return result;
  }
};
}
#endif
