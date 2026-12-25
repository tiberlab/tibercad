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
 * \file KpmOptics.cpp
 * \brief Optical configuration, moment workflows and spectrum reconstruction.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "Kpm.h"
#include "KpmLdos.h"
#include "KpmOccupation.h"
#include "KpmFastCheb.h"
#include "KpmMemory.h"
#include "KpmFermi.h"
#include "KpmLogging.h"
#include "KpmTiming.h"
#include "KpmOpticalBatch.h"
#include "KpmOptions.h"
#include "KpmAdaptiveK.h"
#include "KpmTbpm.h"
#include "tibercad/atomistic/AtomisticStructure.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SolveFailedException.h"
#include "tibercad/io/Messages.h"
#include "tibercad/physics/schroedinger/EigenvalueProblem.h"
#include "libmesh/parallel.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <new>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

extern "C" {
double kpm_optical_gpu_memory_mb();
int kpm_optical_moments(int, const int*, const int*, const libMesh::Complex*,
    const int*, const int*, const libMesh::Complex*, int, int, std::int64_t,
    int, int, int, const double*, int, const double*, void*, double*, char*, int, double, std::int64_t, int, int, double, double*);
int kpm_optical_vectors(int,const int*,const int*,const libMesh::Complex*,
    const int*,const int*,const libMesh::Complex*,int,int,int,int,const double*,int,const double*,
    const libMesh::Complex*,libMesh::Complex*,libMesh::Complex*,double*,char*,int,double,std::int64_t,void*);
int kpm_carrier_lanczos(int,const int*,const int*,const libMesh::Complex*,int,const double*,int,int,
    std::int64_t,int,void*,double*,double*,double*,int*,char*,int);
int kpm_carrier_quadrature(int,const double*,const double*,double*,double*);
void kpm_optical_add(int,double,const double*,double*);
int kpm_optical_reconstruct(int, int, int, const double*, const double*, const double*, double*);
int kpm_optical_cpu_validate(std::size_t,const double*);
int kpm_optical_cpu_contract(int,int,int,double,const void*,const void*,double*);
double kpm_optical_cpu_dot(int,const void*,const void*);
int kpm_optical_cpu_bin_contract(int,int,int,int,int,int,double,double,
    const void*,const void*,const double*,const double*,double*);
int kpm_optical_cpu_stream_bins(int,const int*,const int*,const void*,const int*,const int*,const void*,
    int,int,const double*,int,const double*,int,int,int,const double*,const double*,const void*,void*,void*,double*,double*);
}

namespace {
using Complex = libMesh::Complex;
constexpr double pi = 3.1415926535897932384626433832795;
constexpr double ev_j = 1.602176634e-19, hbar = 1.054571817e-34;
constexpr double epsilon0 = 8.8541878128e-12, light = 299792458.0;
constexpr double kb_ev = 8.617333262145e-5;


// Shared by final and live output: never maintain a second normalization path.
struct OpticalPhoton {
  double sigma,epsilon2,alpha,rate,power;
};
OpticalPhoton optical_photon(double photon,double net,double reverse,const kpm::OpticalOptions& o) {
  const double omega=photon*ev_j/hbar;
  const double sigma=pi*ev_j*ev_j*net/(omega*ev_j);
  const double epsilon2=sigma/(epsilon0*omega);
  const double alpha=sigma/(epsilon0*o.refractive_index*light)*0.01;
  const double prefactor=o.refractive_index*ev_j*ev_j*omega/(epsilon0*hbar*light*light*light)*
      (o.isotropic?1/pi:1/(8*pi*pi));
  const double rate=prefactor*reverse*1e-6,power=rate*photon*ev_j;
  if(!std::isfinite(sigma) || !std::isfinite(epsilon2) || !std::isfinite(alpha) ||
      !std::isfinite(rate) || !std::isfinite(power))
    throw std::runtime_error("Non-finite optical spectrum after occupation integration.");
  return {sigma,epsilon2,alpha,rate,power};
}

// This is an optical-onset proxy for choosing quadrature work, not an
// eigenvalue gap or a Tauc fit. No broadening is applied to output spectra.
class OpticalEdgeRefinement {
  using Values=kpm::AdaptiveK::Values;
  using Group=kpm::AdaptiveK::Group;
  std::size_t points_,net_offset_,edge_end_=0;
  double lo_,hi_,step_,tolerance_;
  bool enabled_,have_anchor_=false;
  double anchor_onset_=0;
  std::size_t anchor_end_=0;
  Values anchor_;
  std::vector<std::size_t> bands_;

  double energy(std::size_t i)const{return lo_+double(i)*step_;}
  double norm(const Values& v,std::size_t first,std::size_t last)const {
    double peak=0;
    for(auto i=first;i<=last;++i)peak=std::max(peak,std::abs(v[net_offset_+i])*lo_/energy(i));
    return peak;
  }
  double relative_error(const kpm::AdaptiveK::Snapshot& s,std::size_t first,std::size_t last)const {
    const double scale=norm(s.value,first,last),error=norm(s.error,first,last);
    return scale>0?error/scale:(error>0?std::numeric_limits<double>::infinity():0.0);
  }
  Values smooth(Values v)const {
    // Two box passes give a triangular detector of width ~2*resolution.
    // Prefix sums make detection O(P), independent of the smoothing width.
    const auto radius=std::size_t(std::min(double(points_-1),std::ceil(0.5*resolution/step_)));
    for(int pass=0;pass<2;++pass) {
      Values prefix(points_+1,0),out(points_);
      for(std::size_t i=0;i<points_;++i)prefix[i+1]=prefix[i]+v[i];
      for(std::size_t i=0;i<points_;++i) {
        const auto first=i>radius?i-radius:0,last=std::min(points_-1,i+radius);
        out[i]=(prefix[last+1]-prefix[first])/double(last-first+1);
      }
      v.swap(out);
    }
    return v;
  }
  bool detect(const kpm::AdaptiveK::Snapshot& s) {
    Values positive(points_);
    double scale=0;
    for(std::size_t i=0;i<points_;++i) {
      positive[i]=std::max(0.0,s.value[net_offset_+i])*lo_/energy(i);
      scale=std::max(scale,positive[i]);
    }
    if(!(scale>0)){status="no_positive_absorption";return false;}
    // Normalize before prefix sums to avoid overflow with physical SI densities.
    for(auto& x:positive)x/=scale;
    positive=smooth(std::move(positive));
    const auto maximum=std::max_element(positive.begin(),positive.end());
    const double peak=*maximum;
    std::size_t feature=std::size_t(maximum-positive.begin()),running=0;
    // First resolved feature: at least 0.1% of the largest smoothed signal,
    // followed by a 20% fall. Monotone spectra use their largest signal.
    for(std::size_t i=1;i<points_;++i) {
      if(positive[i]>positive[running])running=i;
      if(positive[running]>=1e-3*peak && positive[i]<0.8*positive[running] &&
          energy(i)-energy(running)>=resolution) {feature=running;break;}
    }
    const double level=0.01*positive[feature];
    std::size_t crossing=0;
    while(crossing<feature && positive[crossing]<level)++crossing;
    if(crossing==0){status="photon_lower_boundary";return false;}
    const double rise=positive[crossing]-positive[crossing-1];
    onset=energy(crossing-1)+step_*(rise>0?(level-positive[crossing-1])/rise:1);
    status="estimated";return true;
  }
  void set_groups(std::vector<Group>& groups)const {
    groups.resize(6);
    for(auto& g:groups)g.control=false; // Retain full-range diagnostics.
    const auto add=[&](std::size_t first,std::size_t last) {
      Group primary{net_offset_+first,last-first+1,tolerance_};
      for(auto i=first;i<=last;++i)primary.weights.push_back(lo_/energy(i));
      groups.push_back(std::move(primary));
      // Auxiliary nodes are fixed for the entire integration. Retarget only
      // their error norm, never the meaning of cached response components.
      const auto a=std::size_t(std::floor(16.0*first/double(points_-1)));
      const auto b=std::min<std::size_t>(16,std::max(a+1,std::size_t(std::ceil(16.0*last/double(points_-1)))));
      Group auxiliary{3*points_+17*(net_offset_/points_)+a,b-a+1,std::max(0.05,tolerance_)};
      for(auto i=a;i<=b;++i)auxiliary.weights.push_back(lo_/(lo_+double(i)/16*(hi_-lo_)));
      groups.push_back(std::move(auxiliary));
    };
    add(0,edge_end_); // Includes a guard below onset; a lower gap cannot be masked by a high-energy peak.
    std::size_t first=edge_end_;
    for(auto last:bands_){add(first,last);first=last;}
    if(!bands_.empty() && bands_.back()==points_-1)
      for(std::size_t i=0;i<6;++i)groups[i].control=true;
  }
  static double error_ratio(const kpm::AdaptiveK::Snapshot& s,const std::vector<Group>& groups) {
    double worst=0;
    for(const auto& g:groups)if(g.control) {
      double value=0,error=0;
      for(std::size_t i=0;i<g.count;++i) {
        const double w=g.weights.empty()?1:g.weights[i];
        value=std::max(value,std::abs(s.value[g.first+i])*w);
        error=std::max(error,s.error[g.first+i]*w);
      }
      const double ratio=value>0?(error/value)/g.tolerance:
          (error>0?std::numeric_limits<double>::infinity():0.0);
      worst=std::max(worst,ratio);
    }
    return worst;
  }
  static bool errors_small(const kpm::AdaptiveK::Snapshot& s,const std::vector<Group>& groups) {
    return error_ratio(s,groups)<=1;
  }
 public:
  double resolution,onset=std::numeric_limits<double>::quiet_NaN();
  double onset_shift=std::numeric_limits<double>::infinity();
  double spectrum_change=std::numeric_limits<double>::infinity();
  double edge_error=std::numeric_limits<double>::infinity();
  double edge_aux_error=std::numeric_limits<double>::infinity(),target_error_ratio=0,frontier=0,edge_upper=0;
  int confirmations=0;
  bool edge_stable=false;
  std::string stage="all",status="disabled";
  OpticalEdgeRefinement(const kpm::OpticalOptions& o,int net_kind,double resolving_width)
      :points_(o.photon_points),net_offset_(std::size_t(net_kind)*points_),
       lo_(o.photon[0]),hi_(o.photon[1]),step_((hi_-lo_)/double(points_-1)),
       tolerance_(o.k_tolerance),enabled_(o.k_refinement_target=="band_edge"),
       resolution(std::max(step_,resolving_width)),frontier(hi_),edge_upper(hi_) {}

  bool update(const kpm::AdaptiveK::Snapshot& s,std::vector<Group>& groups) {
    if(!enabled_){target_error_ratio=error_ratio(s,groups);return true;}
    if(!detect(s)) {
      onset=std::numeric_limits<double>::quiet_NaN();
      edge_stable=have_anchor_=false;confirmations=0;bands_.clear();
      onset_shift=spectrum_change=edge_error=edge_aux_error=std::numeric_limits<double>::infinity();
      stage="all_unresolved_onset";frontier=edge_upper=hi_;
      groups.resize(6);for(auto& g:groups)g.control=true;
      target_error_ratio=error_ratio(s,groups);return true;
    }
    const double width=std::max(8*resolution,0.2*std::max(onset,resolution));
    const auto end=std::min(points_-1,std::max<std::size_t>(1,
        std::size_t(std::ceil((std::min(hi_,onset+width)-lo_)/step_))));
    const auto compare_end=std::max(end,anchor_end_);
    const double scale=norm(s.value,0,compare_end);
    onset_shift=have_anchor_?std::abs(onset-anchor_onset_):std::numeric_limits<double>::infinity();
    spectrum_change=have_anchor_?0:std::numeric_limits<double>::infinity();
    if(have_anchor_)for(std::size_t i=0;i<=compare_end;++i)
      spectrum_change=std::max(spectrum_change,
          std::abs(s.value[net_offset_+i]-anchor_[i])*lo_/energy(i)/
          std::max(scale,std::numeric_limits<double>::min()));
    edge_error=relative_error(s,0,end);
    const bool unchanged=have_anchor_ && onset_shift<=resolution && spectrum_change<=tolerance_;
    if(!unchanged) {
      edge_stable=false;confirmations=0;bands_.clear();
      anchor_.assign(s.value.begin()+net_offset_,s.value.begin()+net_offset_+points_);
      anchor_onset_=onset;anchor_end_=end;have_anchor_=true;
    }else if(!edge_stable) {
      // Three accepted refinements against the SAME anchor prevent slow drift
      // from passing a sequence of pairwise small changes.
      if(edge_error<=tolerance_)++confirmations;
      else confirmations=0;
      edge_stable=confirmations>=3;
    }
    if(!edge_stable)edge_end_=end;
    edge_upper=energy(edge_end_);
    set_groups(groups);
    // Primary AND broadened auxiliary edge errors must pass before moving up.
    if(edge_stable && !errors_small(s,groups)) {
      // Higher-energy groups may fail without invalidating the established edge.
      const bool edge_ok=errors_small(s,{groups[6],groups[7]});
      if(!edge_ok){edge_stable=false;confirmations=0;bands_.clear();set_groups(groups);}
    }
    if(edge_stable) {
      while(errors_small(s,groups)) {
        const auto last=bands_.empty()?edge_end_:bands_.back();
        if(last==points_-1) {
          // A window ending at the edge still needs all requested channels.
          for(std::size_t i=0;i<6;++i)groups[i].control=true;
          break;
        }
        const auto increment=bands_.size()>0?last-edge_end_:std::max<std::size_t>(2,
            std::size_t(std::ceil(width/step_)));
        bands_.push_back(std::min(points_-1,last+increment));
        set_groups(groups);
      }
    }
    edge_aux_error=error_ratio(s,{groups[7]})*groups[7].tolerance;
    target_error_ratio=error_ratio(s,groups);
    const auto frontier_index=bands_.empty()?edge_end_:bands_.back();
    frontier=frontier_index==points_-1?hi_:energy(frontier_index);
    stage=edge_stable?(frontier_index==points_-1?"full":"higher_energy"):"band_edge";
    return edge_stable;
  }
};

// Full, sorted, one-based CSR, including a diagonal entry in every row.
struct OpticalMatrix {
  int n = 0;
  std::vector<int> rows, columns;
  std::vector<Complex> values;
};
OpticalMatrix full_matrix(int n, const std::vector<int>& rows,
    const std::vector<int>& columns, const std::vector<Complex>& values)
{
  kpm::PhaseTimer timer(kpm::Prepare);
  if (n < 1 || rows.size() != std::size_t(n)+1 || (rows[0] != 0 && rows[0] != 1))
    throw std::runtime_error("Invalid KPM optical CSR dimensions or index base.");
  const int base = rows.front();
  const auto entries = std::int64_t(rows.back())-base;
  if (entries < 0 || std::uint64_t(entries) > values.size() || std::uint64_t(entries) > columns.size())
    throw std::runtime_error("Invalid KPM optical CSR entry count.");
  bool upper = false, lower = false;
  double scale = 1;
  for (int i=0; i<n; ++i) {
    if (rows[i] < base || rows[i] > rows[i+1]) throw std::runtime_error("Nonmonotone optical CSR rows.");
    for (int p=rows[i]-base; p<rows[i+1]-base; ++p) {
      const int j = columns[p]-base;
      if (j<0 || j>=n || !std::isfinite(values[p].real()) || !std::isfinite(values[p].imag()))
        throw std::runtime_error("Invalid optical CSR column or coefficient.");
      if (values[p] != Complex()) { upper |= j>i; lower |= j<i; }
      scale = std::max(scale,std::abs(values[p]));
    }
  }
  const bool triangular = !(upper && lower);
  std::vector<std::vector<std::pair<int,Complex>>> by_row(n);
  for (int i=0; i<n; ++i) {
    by_row[i].emplace_back(i,0);
    for (int p=rows[i]-base; p<rows[i+1]-base; ++p) {
      const int j=columns[p]-base;
      if (values[p] == Complex()) continue;
      by_row[i].emplace_back(j,values[p]);
      if (triangular && i!=j) by_row[j].emplace_back(i,std::conj(values[p]));
    }
  }
  OpticalMatrix out; out.n=n; out.rows.reserve(std::size_t(n)+1);out.rows.push_back(1);
  std::size_t capacity=0;
  for(const auto& row:by_row)capacity+=row.size();
  capacity=std::min(capacity,std::size_t(std::numeric_limits<int>::max()-1));
  out.columns.reserve(capacity);out.values.reserve(capacity);
  for (auto& row:by_row) {
    std::sort(row.begin(),row.end(),[](const auto& a,const auto& b){return a.first<b.first;});
    for (std::size_t p=0; p<row.size();) {
      const int column=row[p].first;
      Complex value=0;
      do {value+=row[p++].second;} while(p<row.size() && row[p].first==column);
      if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        throw std::runtime_error("Non-finite merged optical CSR coefficient.");
      if (out.values.size() >= std::size_t(std::numeric_limits<int>::max()-1))
        throw std::runtime_error("KPM optics full CSR exceeds 32-bit indexing.");
      out.columns.push_back(column+1); out.values.push_back(value);
    }
    out.rows.push_back(static_cast<int>(out.values.size())+1);
  }
  by_row.clear();
  const double tolerance=1e-10*scale;
  for(int i=0;i<n;++i) for(int p=out.rows[i]-1;p<out.rows[i+1]-1;++p) {
    const int j=out.columns[p]-1;
    if(triangular && i!=j)continue; // Conjugate entries were constructed above.
    const auto first=out.columns.begin()+out.rows[j]-1,last=out.columns.begin()+out.rows[j+1]-1;
    const auto match=std::lower_bound(first,last,i+1);
    if (match==last || *match!=i+1 || std::abs(out.values[p]-std::conj(out.values[match-out.columns.begin()]))>tolerance)
      throw std::runtime_error("KPM optical operator is not Hermitian.");
    if(i==j) out.values[p]=Complex(out.values[p].real(),0);
  }
  return out;
}
void add_matrix(OpticalMatrix& a, OpticalMatrix b, double weight)
{
  if (a.n==0) { for(auto& x:b.values)x*=weight; a=std::move(b); return; }
  if(a.n!=b.n)throw std::runtime_error("Optical operator dimension differs from H.");
  OpticalMatrix out;out.n=a.n;out.rows.reserve(std::size_t(a.n)+1);out.rows.push_back(1);
  const auto capacity=std::min(a.values.size()+b.values.size(),std::size_t(std::numeric_limits<int>::max()-1));
  out.columns.reserve(capacity);out.values.reserve(capacity);
  for(int i=0;i<a.n;++i) {
    int p=a.rows[i]-1,q=b.rows[i]-1;
    const int pe=a.rows[i+1]-1,qe=b.rows[i+1]-1;
    while(p<pe || q<qe) {
      const int ca=p<pe?a.columns[p]:std::numeric_limits<int>::max();
      const int cb=q<qe?b.columns[q]:std::numeric_limits<int>::max();
      const int column=std::min(ca,cb);Complex value=0;
      if(ca==column)value+=a.values[p++];
      if(cb==column)value+=weight*b.values[q++];
      if(out.values.size()>=std::size_t(std::numeric_limits<int>::max()-1))
        throw std::runtime_error("Optical CSR sum exceeds 32-bit indexing.");
      out.columns.push_back(column);out.values.push_back(value);
    }
    out.rows.push_back(static_cast<int>(out.values.size())+1);
  }
  a=std::move(out);
}
void hash_matrix(kpm::Fingerprint& hash,const OpticalMatrix& a)
{
  hash.add(a.n);
  hash.append(a.rows.data(),a.rows.size()*sizeof(int));
  hash.append(a.columns.data(),a.columns.size()*sizeof(int));
  // Retain a light fingerprint only; neither H nor the optical matrix is cached.
  // Coefficients must match exactly; conservatively recompute after any change.
  for(const auto& z:a.values) {
    hash.add(z.real()); hash.add(z.imag());
  }
}
std::pair<double,double> optical_bounds(const OpticalMatrix& h)
{
  kpm::PhaseTimer timer(kpm::Bounds);
  double lower=std::numeric_limits<double>::infinity(),upper=-lower;
  for(int i=0;i<h.n;++i) {
    double diagonal=0,radius=0;
    for(int p=h.rows[i]-1;p<h.rows[i+1]-1;++p)
      if(h.columns[p]==i+1)diagonal=h.values[p].real();else radius+=std::abs(h.values[p]);
    lower=std::min(lower,diagonal-radius);upper=std::max(upper,diagonal+radius);
  }
  const double center=0.5*lower+0.5*upper;
  const double half=std::max(0.505*(upper-lower),1e-8*std::max(1.0,std::abs(center)));
  if(!std::isfinite(center) || !std::isfinite(half) || half<=0)
    throw std::runtime_error("Invalid Gershgorin bounds for KPM optics.");
  return {center,half};
}
void scale_hamiltonian(OpticalMatrix& h,double center,double half)
{
  for(int i=0;i<h.n;++i)for(int p=h.rows[i]-1;p<h.rows[i+1]-1;++p)
    h.values[p]=(h.values[p]-(h.columns[p]==i+1?center:0.0))/half;
}
// CPU batches and CUDA resident histories need no caller-owned history.
// Status 5 requests host backing when the selected algorithm needs it.
struct OpticalHistory {
  std::unique_ptr<kpm::LdosBuffer> mapped;
  std::vector<Complex> resident;
  template<class Operation>
  int run(const std::string& directory,const char* label,int n,int count,
      double free_bytes,const Operation& operation)
  {
    if(mapped)return operation(mapped->data());
    if(!resident.empty())return operation(resident.data());
    {
      const int status=operation(nullptr);
      if(status!=5)return status;
    }
    if(double(n)*count*sizeof(Complex)<=free_bytes) {
      try {resident.resize(std::size_t(n)*count);}
      catch(const std::bad_alloc&) {} // Use reclaimable storage below.
      if(!resident.empty())return operation(resident.data());
    }
    mapped=std::make_unique<kpm::LdosBuffer>(directory,std::size_t(n),2*std::size_t(count),label);
    return operation(mapped->data());
  }
};
// All records of one optical run share a spectral scale, bin plan and FFT
// buffers. Only recurrence histories may spill to a temporary mapping.
int fast_photon_record(kpm::FastCheb& transform,OpticalHistory& history,const std::string& directory,
    const OpticalMatrix& h,const OpticalMatrix& p,const kpm::OpticalOptions& o,
    const kpm::OccupationFilters& filter,std::int64_t seed,int max_batch,bool gpu,
    double history_budget,std::int64_t operator_tag,std::vector<double>& result,std::array<char,512>& error)
{
  if(gpu && h.n>64) {
    kpm::OpticalBatchRecord record;
    record.hr=h.rows.data();record.hc=h.columns.data();record.hv=h.values.data();
    record.pr=p.rows.data();record.pc=p.columns.data();record.pv=p.values.data();
    record.initial=filter.initial.data();record.ni=int(filter.initial.size());
    record.final=filter.final.data();record.nf=int(filter.final.size());record.seed=seed;record.operator_tag=operator_tag;
    double mass=0;transform.reset();
    const int code=kpm_optical_gpu_stream(h.n,o.moments,o.probes,&record,o.workspace_mb,
        transform.gpu_data(true,true),&mass,error.data(),int(error.size()));
    if(code!=6) {
      if(!code){kpm::PhaseTimer fft(kpm::FastChebTransform);result=transform.finish(mass,o.probes);}
      return code;
    }
    error.fill(0);
  }
  const Complex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
  std::uint64_t state=static_cast<std::uint64_t>(seed);if(!state)state=1;
  std::vector<Complex> starts(std::size_t(h.n)*max_batch);
  std::vector<double> masses(max_batch);
  double trace_mass=0;
  transform.reset();
  for(int first=0;first<o.probes;) {
    const int batch=std::min(max_batch,o.probes-first),rows=h.n*batch;
    for(int j=0;j<rows;++j) {
      state^=state<<13;state^=state>>7;state^=state<<17;starts[j]=phases[state>>62];
    }
    const int status=history.run(directory,"fastcheb",rows,2*o.moments,history_budget,[&](void* data){
      if(!data)return 5;
      auto* left=static_cast<Complex*>(data);
      auto* right=left+std::size_t(rows)*o.moments;
      const int code=kpm_optical_vectors(h.n,h.rows.data(),h.columns.data(),h.values.data(),
          p.rows.data(),p.columns.data(),p.values.data(),o.moments,batch,gpu,
          int(filter.initial.size()),filter.initial.data(),int(filter.final.size()),filter.final.data(),
          starts.data(),left,right,masses.data(),error.data(),int(error.size()),o.workspace_mb,operator_tag,
          transform.gpu_data(first==0,first+batch==o.probes));
      if(!code && !gpu) {
        kpm::PhaseTimer fft(kpm::FastChebTransform);
        transform.add(rows,left,right);
        kpm_profile_count(kpm::FastChebRows,rows);
      }
      return code;
    });
    if(status)return status;
    for(int r=0;r<batch;++r)trace_mass+=masses[r];
    first+=batch;
  }
  {
    kpm::PhaseTimer fft(kpm::FastChebTransform);
    result=transform.finish(trace_mass,o.probes);
  }
  return 0;
}
// Rank-local, compute-only optical state. Keep transform plans/history alive
// across K records; all provider, cache and occupation decisions stay on root.
kpm::MpiPacket optical_mpi_packet(const OpticalMatrix& h,const OpticalMatrix& p,
    const kpm::OpticalOptions& o,const kpm::OccupationFilters& filter,
    std::int64_t seed,std::int64_t tag,double center,double half,bool gpu,bool guide) {
  kpm::MpiPacket task;
  task.integers={h.n,o.moments,o.probes,o.method=="fastcheb"?1:(o.method=="tbpm"?2:0),
      int(gpu),int(o.block_auto),o.block_size,int(filter.initial.size()),int(filter.final.size()),
      int(h.values.size()),int(p.values.size()),o.initial_bins,o.final_bins,o.photon_points,int(guide),int(o.workspace_auto)};
  for(const auto* values:{&h.rows,&h.columns,&p.rows,&p.columns})
    task.integers.insert(task.integers.end(),values->begin(),values->end());
  task.seeds={seed,tag};
  task.reals={center,half,o.workspace_mb,o.tbpm_broadening,o.tbpm_time_step,
      o.valence[0],o.valence[1],o.conduction[0],o.conduction[1],o.photon[0],o.photon[1]};
  task.reals.insert(task.reals.end(),filter.initial.begin(),filter.initial.end());
  task.reals.insert(task.reals.end(),filter.final.begin(),filter.final.end());
  task.values=h.values;task.values.insert(task.values.end(),p.values.begin(),p.values.end());
  return task;
}
class MpiOpticalWorker {
  OpticalHistory history_,guide_history_;
  std::unique_ptr<kpm::FastCheb> fast_,guide_;
  std::unique_ptr<kpm::Tbpm> tbpm_;
  std::vector<int> shape_;
  std::vector<double> energies_;
  double budget_=0;
 public:
  std::size_t host_workers=1;
  void clear() {
    fast_.reset();guide_.reset();tbpm_.reset();
    history_=OpticalHistory();guide_history_=OpticalHistory();shape_.clear();energies_.clear();
  }
  kpm::MpiPacket run(kpm::MpiPacket& task) {
    kpm::PhaseTimer numeric(kpm::OpticalWall);
    const auto& i=task.integers;const auto& r=task.reals;
    if(i.size()<16 || r.size()<11 || task.seeds.size()!=2)
      throw std::runtime_error("Incomplete MPI optical task");
    const int n=i[0],ni=i[7],nf=i[8],nh=i[9],np=i[10],method=i[3];
    if(n<1 || i[1]<2 || i[2]<1 || ni<1 || nf<1 || nh<0 || np<0 ||
        i.size()!=16+2*(std::size_t(n)+1)+std::size_t(nh)+np ||
        r.size()!=11+std::size_t(ni)+nf || task.values.size()!=std::size_t(nh)+np)
      throw std::runtime_error("Invalid MPI optical task shape");
    OpticalMatrix h,p;h.n=p.n=n;
    std::size_t cursor=16;
    const auto take=[&](std::size_t size) {
      std::vector<int> values(i.begin()+cursor,i.begin()+cursor+size);cursor+=size;return values;
    };
    h.rows=take(std::size_t(n)+1);h.columns=take(nh);
    p.rows=take(std::size_t(n)+1);p.columns=take(np);
    h.values.assign(task.values.begin(),task.values.begin()+nh);
    p.values.assign(task.values.begin()+nh,task.values.end());
    kpm::OpticalOptions o;o.moments=i[1];o.probes=i[2];o.block_auto=i[5];o.block_size=i[6];
    o.initial_bins=i[11];o.final_bins=i[12];o.photon_points=i[13];o.workspace_mb=r[2];
    if(i[15]) {
      if(!(budget_>0)) {
        budget_=kpm::optical_workspace_mb(8.0*o.moments*o.moments)/std::max<std::size_t>(1,host_workers);
        if(i[4])budget_=std::min(budget_,0.5*kpm_optical_gpu_memory_mb());
      }
      o.workspace_mb=std::min(o.workspace_mb,budget_);
      if(!(o.workspace_mb>0))throw std::runtime_error("Insufficient MPI worker optical memory");
    }
    o.tbpm_broadening=r[3];o.tbpm_time_step=r[4];o.valence={r[5],r[6]};
    o.conduction={r[7],r[8]};o.photon={r[9],r[10]};
    o.method=method==1?"fastcheb":(method==2?"tbpm":"two_energy");
    kpm::OccupationFilters filter;
    filter.initial.assign(r.begin()+11,r.begin()+11+ni);
    filter.final.assign(r.begin()+11+ni,r.end());
    const bool gpu=i[4]!=0;
    const std::vector<int> shape{n,o.moments,o.probes,method,i[4],i[5],i[6],i[11],i[12],i[13]};
    const std::vector<double> energies(r.begin(),r.begin()+11);
    if(shape!=shape_ || energies!=energies_) {
      clear();shape_=shape;energies_=energies;
    }
    const auto directory=std::filesystem::temp_directory_path().string();
    const double center=r[0],half=r[1],history_budget=0.20*o.workspace_mb*1048576.0;
    const auto batch_for=[&](const kpm::OpticalOptions& options) {
      const int limit=std::numeric_limits<int>::max()/2/n;
      if(limit<1)throw std::runtime_error("MPI optical batch exceeds native index range");
      return std::max(1,int(std::min({double(options.probes),double(limit),
          std::floor(0.20*options.workspace_mb*1048576.0/(16.0*n*(2.0*options.moments+8)))})));
    };
    kpm::MpiPacket result;
    result.reals.resize(method?std::size_t(o.photon_points)+1:std::size_t(o.moments)*o.moments);
    std::array<char,512> error{};int status=0;
    if(method==1) {
      const int batch=batch_for(o);
      if(!fast_) {auto options=o;options.workspace_mb*=0.60;
        fast_=std::make_unique<kpm::FastCheb>(options,center,half,n*batch,gpu);}
      status=fast_photon_record(*fast_,history_,directory,h,p,o,filter,task.seeds[0],batch,gpu,
          history_budget,task.seeds[1],result.reals,error);
    }else if(method==2) {
      if(!tbpm_)tbpm_=std::make_unique<kpm::Tbpm>(o,center,half);
      kpm::OpticalBatchRecord record;
      record.hr=h.rows.data();record.hc=h.columns.data();record.hv=h.values.data();
      record.pr=p.rows.data();record.pc=p.columns.data();record.pv=p.values.data();
      record.initial=filter.initial.data();record.ni=ni;record.final=filter.final.data();record.nf=nf;
      record.seed=task.seeds[0];record.operator_tag=task.seeds[1];
      status=tbpm_->record(n,record,o,gpu,result.reals.data(),error.data(),error.size());
    }else {
      int tile=o.block_auto?std::min(o.moments,256):std::min(o.block_size,o.moments);
      if(o.block_auto) {
        const double per_column=sizeof(Complex)*double(n)*(gpu?3:1);
        const int fit=int(std::min(double(o.moments),std::floor(o.workspace_mb*262144.0/per_column)));
        tile=std::max(1,std::min({o.moments,gpu?1024:256,fit}));
      }
      const double vectors=o.workspace_mb*1048576.0/sizeof(Complex);
      while(tile>1 && (gpu?7.0+3.0*tile:6.0+tile)*n>vectors)--tile;
      if((gpu?7.0+3.0*tile:6.0+tile)*n>vectors)
        throw std::runtime_error("MPI optical workspace cannot hold a recurrence tile");
      const double available=std::max(0.0,(vectors-(gpu?7.0+3.0*tile:6.0+tile)*n)*sizeof(Complex));
      double mass=0;
      status=history_.run(directory,"mpi-optics",n,o.moments,available,[&](void* data){
        return kpm_optical_moments(n,h.rows.data(),h.columns.data(),h.values.data(),
            p.rows.data(),p.columns.data(),p.values.data(),o.moments,o.probes,task.seeds[0],tile,gpu,
            ni,filter.initial.data(),nf,filter.final.data(),data,result.reals.data(),
            error.data(),error.size(),o.workspace_mb,task.seeds[1],o.block_auto?1:0,0,1.0,&mass);
      });
    }
    if(status)throw std::runtime_error(error[0]?error.data():"MPI optical recurrence failed");
    if(i[14] && method==1) {
      auto options=o;options.moments=std::min(64,o.moments);
      options.initial_bins=std::min(64,o.initial_bins);options.final_bins=std::min(64,o.final_bins);
      options.photon_points=17;options.workspace_mb*=0.1;
      const int batch=batch_for(options);
      if(!guide_) {auto fft=options;fft.workspace_mb*=0.60;
        guide_=std::make_unique<kpm::FastCheb>(fft,center,half,n*batch,gpu);}
      std::vector<double> auxiliary;
      status=fast_photon_record(*guide_,guide_history_,directory,h,p,options,filter,task.seeds[0],
          batch,gpu,0.2*options.workspace_mb*1048576.0,task.seeds[1],auxiliary,error);
      if(status)throw std::runtime_error(error[0]?error.data():"MPI adaptive optical guide failed");
      result.reals.insert(result.reals.end(),auxiliary.begin(),auxiliary.end());
    }
    return result;
  }
};

using Weight=kpm::OpticalWeight;
using Tables=std::array<std::vector<double>,3>;
constexpr int bare_index=int(Weight::bare),forward_index=int(Weight::forward),reverse_index=int(Weight::reverse);
const char* weight_name(int kind)
{
  return kind==bare_index?"bare":(kind==forward_index?"absorption":"emission");
}
std::vector<double> integrated_basis(int orders,int bins,const std::array<double,2>& window,
    double center,double half)
{
  std::vector<double> a(std::size_t(orders)*bins);
  const double angle=pi/(orders+1),cot=1/std::tan(angle),step=(window[1]-window[0])/bins;
  std::vector<double> factors(orders);
  for(int m=1;m<orders;++m)
    factors[m]=4*((orders-m+1)*std::cos(m*angle)+std::sin(m*angle)*cot)/((orders+1)*pi*m);
  for(int i=0;i<bins;++i) {
    const double lo=std::acos(std::clamp((window[0]+i*step-center)/half,-1.0,1.0));
    const double hi=std::acos(std::clamp((window[0]+(i+1)*step-center)/half,-1.0,1.0));
    a[std::size_t(i)*orders]=(lo-hi)/pi;
    for(int m=1;m<orders;++m) {
      // Difference-of-sines form avoids cancellation for narrow energy bins.
      a[std::size_t(i)*orders+m]=factors[m]*std::cos(m*(lo+hi)*0.5)*std::sin(m*(lo-hi)*0.5);
    }
  }
  return a;
}

// Ai^T Re(L^dagger R) Af = Re[(L Ai)^dagger (R Af)]. This is the
// existing two_energy bin quadrature, not FastCheb's photon correlation.
// Keep full moments for cache records and when the projected geometry costs more.
class CpuTwoEnergyGrid {
  int n_,m_,ni_,nf_,max_rows_,prepared_pitch_=0;
  double budget_;
  std::vector<double> ai_,af_,record_;
  std::vector<Complex> left_,right_;
  void reserve_rows(int rows) {
    if(rows<1 || rows>max_rows_)throw std::runtime_error("CPU two-energy projected vectors exceed workspace.");
    if(left_.size()>=std::size_t(rows)*ni_ && right_.size()>=std::size_t(rows)*nf_)return;
    std::vector<Complex>().swap(left_);std::vector<Complex>().swap(right_);
    left_.resize(std::size_t(rows)*ni_);right_.resize(std::size_t(rows)*nf_);
  }
  void contract(int rows,int leading,int offset,int probes,double mass,double raw00,double factor,double* total) {
    kpm::PhaseTimer contraction(kpm::OpticalCpuContract);(void)contraction;
    if(kpm_optical_cpu_bin_contract(rows,leading,ni_,nf_,m_,probes,mass,raw00,
        left_.data()+offset,right_.data()+offset,ai_.data(),af_.data(),record_.data()))
      throw std::runtime_error("Non-finite CPU two-energy projected bin integrals.");
    kpm_optical_add(int(record_.size()),factor,record_.data(),total);
  }
 public:
  static bool eligible(const kpm::OpticalOptions& o,int n) {
    const double bins=double(o.initial_bins)+o.final_bins;
    const double grid=double(o.initial_bins)*o.final_bins;
    const double budget=o.workspace_mb*1048576.0;
    return n>0 && n<=std::numeric_limits<int>::max()/2 &&
        grid<=std::numeric_limits<int>::max() &&
        double(o.moments)*bins+grid<0.8*double(o.moments)*o.moments &&
        8.0*o.moments*bins+8*grid+16.0*n*bins<0.7*budget &&
        16.0*n*9<0.2*budget;
  }
  CpuTwoEnergyGrid(const kpm::OpticalOptions& o,int n,double center,double half)
      :n_(n),m_(o.moments),ni_(o.initial_bins),nf_(o.final_bins),
       budget_(o.workspace_mb*1048576.0),
       ai_(integrated_basis(m_,ni_,o.valence,center,half)),
       af_(integrated_basis(m_,nf_,o.conduction,center,half)),record_(std::size_t(ni_)*nf_) {
    const double remaining=0.7*budget_-8.0*(double(ai_.size())+af_.size()+record_.size());
    max_rows_=int(std::min(double(std::numeric_limits<int>::max()/2),
        std::floor(remaining/(16.0*(double(ni_)+nf_)))));
    reserve_rows(n_);
  }
  int rows_limit()const{return max_rows_;}
  int size()const{return int(record_.size());}
  void prepare(int rows,const Complex* left,const Complex* right) {
    kpm::PhaseTimer cpu(kpm::OpticalCpu),projection(kpm::OpticalCpuGridProjection);
    (void)cpu;(void)projection;
    prepared_pitch_=0;
    if(rows>max_rows_)return;
    try{reserve_rows(rows);}
    catch(const std::bad_alloc&) {
      std::vector<Complex>().swap(left_);std::vector<Complex>().swap(right_);return;
    }
    kpm_fastcheb_project(rows,m_,ni_,left,ai_.data(),left_.data());
    kpm_fastcheb_project(rows,m_,nf_,right,af_.data(),right_.data());
    prepared_pitch_=rows;
  }
  void add(int rows,int history_pitch,int offset,const Complex* left,const Complex* right,
      int probes,double mass,double factor,double* total) {
    kpm::PhaseTimer cpu(kpm::OpticalCpu);(void)cpu;
    int pitch=prepared_pitch_,first=offset;
    if(!pitch) {
      kpm::PhaseTimer projection(kpm::OpticalCpuGridProjection);(void)projection;
      reserve_rows(rows);pitch=rows;first=0;
      kpm_fastcheb_project_ld(rows,history_pitch,m_,ni_,left,ai_.data(),left_.data());
      kpm_fastcheb_project_ld(rows,history_pitch,m_,nf_,right,af_.data(),right_.data());
    }
    const double raw00=kpm_optical_cpu_dot(rows,left,right);
    contract(rows,pitch,first,probes,mass,raw00,factor,total);
    kpm_profile_count(kpm::OpticalCpuGridRecords,1);
  }
  // One probe and one recurrence tile at a time: memory does not grow as N*M.
  // Normalization uses total R on every probe, preserving the original estimator.
  double stream(const OpticalMatrix& h,const OpticalMatrix& p,const kpm::OccupationFilters& filter,
      std::int64_t seed,int probes,double factor,double* total) {
    kpm::PhaseTimer cpu(kpm::OpticalCpu);(void)cpu;
    prepared_pitch_=0;reserve_rows(n_);
    const int tile=int(std::min({double(m_),512.0,std::floor(0.2*budget_/(16.0*n_))-8}));
    if(tile<1)throw std::runtime_error("CPU two-energy recurrence tile exceeds workspace.");
    std::vector<Complex> start(n_);
    const Complex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    std::uint64_t rng=static_cast<std::uint64_t>(seed);if(!rng)rng=1;
    double trace=0;
    for(int probe=0;probe<probes;++probe) {
      for(auto& value:start) {
        rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;value=phases[rng>>62];
      }
      double mass=0,raw00=0;
      if(kpm_optical_cpu_stream_bins(n_,h.rows.data(),h.columns.data(),h.values.data(),
          p.rows.data(),p.columns.data(),p.values.data(),m_,int(filter.initial.size()),filter.initial.data(),
          int(filter.final.size()),filter.final.data(),tile,ni_,nf_,ai_.data(),af_.data(),start.data(),
          left_.data(),right_.data(),&mass,&raw00))
        throw std::runtime_error("CPU two-energy streaming recurrence failed (allocation or non-finite result).");
      contract(n_,n_,0,probes,mass,raw00,factor,total);trace+=mass;
      kpm_profile_count(kpm::OpticalCpuGridStreamProbes,1);
    }
    if(!std::isfinite(trace))throw std::runtime_error("Non-finite CPU two-energy streaming trace.");
    kpm_profile_count(kpm::OpticalCpuGridRecords,1);
    return trace/probes;
  }
};

kpm::MomentKey optical_key(const libMesh::Point& k,int channel)
{
  kpm::MomentKey key{};
  for(int i=0;i<3;++i) {
    if(!std::isfinite(k(i)) || std::abs(k(i))>9e8)throw std::runtime_error("Optical k-point outside cache coordinate range.");
    key[i]=key[i+3]=std::llround(k(i)*1e10);
  }
  key[6]=channel+1;return key;
}
kpm::MomentKey population_key(const libMesh::Point& k,int channel,const kpm::OpticalOptions& o,int kind)
{
  auto key=optical_key(k,channel);
  static_assert(sizeof(double)==sizeof(std::int64_t),"Cache requires 64-bit double.");
  std::memcpy(&key[3],&o.temperature,sizeof(double));
  std::memcpy(&key[4],&o.mu_v,sizeof(double));
  kpm::Fingerprint weights;
  weights.add(o.mu_c);
  weights.add(o.valence[1]);weights.add(o.conduction[0]);
  const auto signature=weights.value();std::memcpy(&key[5],&signature,sizeof(signature));
  key[6]=channel+1+3*kind;
  return key;
}
std::string cache_reason(const std::exception& error)
{
  const std::string message=error.what(),prefix="num_moments changed from ";
  if(message.compare(0,prefix.size(),prefix)==0) {
    std::istringstream input(message.substr(prefix.size()));
    std::int64_t before=0,after=0;std::string to;
    if((input>>before>>to>>after) && before>0 && after>0 &&
        before<=std::numeric_limits<int>::max() && after<=std::numeric_limits<int>::max()) {
      const auto m=std::llround(std::sqrt(double(before))),n=std::llround(std::sqrt(double(after)));
      if(m*m==before && n*n==after)
        return "optics.num_moments changed from "+std::to_string(m)+" to "+std::to_string(n);
    }
  }
  if(message=="Hamiltonian provider or atomic structure changed")
    return "optical algorithm, spectral bounds, band separator, polarization or structure changed";
  if(message=="backend or gpu_sparse_format changed")return "optical backend changed";
  return message;
}
// All populations have already acted on the states, before Jackson broadening.
double interpolate(const std::vector<double>& density,const kpm::OpticalOptions& o,double ei,double ef)
{
  if(ei<o.valence[0] || ei>o.valence[1] || ef<o.conduction[0] || ef>o.conduction[1])return 0;
  const double x=std::clamp((ei-o.valence[0])/(o.valence[1]-o.valence[0])*o.initial_bins-0.5,0.0,double(o.initial_bins-1));
  const double y=std::clamp((ef-o.conduction[0])/(o.conduction[1]-o.conduction[0])*o.final_bins-0.5,0.0,double(o.final_bins-1));
  const int i=int(x),j=int(y),ii=std::min(i+1,o.initial_bins-1),jj=std::min(j+1,o.final_bins-1);
  const double a=x-i,b=y-j;
  const auto at=[&](int u,int v){return density[std::size_t(v)*o.initial_bins+u];};
  return (1-b)*((1-a)*at(i,j)+a*at(ii,j))+b*((1-a)*at(i,jj)+a*at(ii,jj));
}
std::pair<double,double> photon_integrals(const std::vector<double>& net,const std::vector<double>& emission,
    const kpm::OpticalOptions& o,double photon)
{
  const double lo=std::max(o.valence[0],o.conduction[0]-photon);
  const double hi=std::min(o.valence[1],o.conduction[1]-photon);
  if(lo>=hi || (net.empty() && emission.empty()))return {0,0};
  std::vector<double> cuts{lo,hi};
  const auto add=[&](double e){if(e>lo && e<hi)cuts.push_back(e);};
  for(int i=0;i<o.initial_bins;++i)add(o.valence[0]+(i+0.5)*(o.valence[1]-o.valence[0])/o.initial_bins);
  for(int j=0;j<o.final_bins;++j)add(o.conduction[0]+(j+0.5)*(o.conduction[1]-o.conduction[0])/o.final_bins-photon);
  std::sort(cuts.begin(),cuts.end());cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
  std::pair<double,double> result{};
  // On each segment a bilinear interpolant is quadratic along the photon
  // diagonal. Two Gauss nodes integrate it exactly for both spectra.
  for(std::size_t i=1;i<cuts.size();++i) {
    const double mid=0.5*(cuts[i-1]+cuts[i]),half=0.5*(cuts[i]-cuts[i-1]);
    for(double node:{-0.5773502691896258,0.5773502691896258}) {
      const double ei=mid+half*node,ef=ei+photon;
      if(!net.empty())result.first+=half*interpolate(net,o,ei,ef);
      if(!emission.empty())result.second+=half*interpolate(emission,o,ei,ef);
    }
  }
  return result;
}
}

void Kpm::init_optics()
{
  if(compiled_object_size()!=sizeof(Kpm))
    throw InitFailedException("KPM object files were compiled with different class sizes. "
        "Rebuild the complete kpm module using its Makefile (make -C modules/kpm). "
        "If invoking build_module directly, remove stale kpm C++ objects first.");
  if(!(_plot_optical_transitions || _plot_optical_absorption || _plot_spontaneous_emission || _plot_optical_gain)) {
    const auto* sampling=kpm::option_block(get_options(),"k_integration");
    if(!_gamma_point_calculation && sampling && sampling->get_option("method",std::string("wedge"))=="iai")
      throw InitFailedException("KPM k_integration.method = iai requires an optical photon output. Use wedge or gmp for other observables.");
    return;
  }
  if(!get_options().has_submodel("optics"))throw InitFailedException("KPM optical outputs require an optics block.");
  if(_hamiltonian->get_type()!="empirical_tb" || !_hamiltonian->get_atomistic_structure())
    throw InitFailedException("KPM optics currently requires an empirical_tb Hamiltonian and Atomistic structure.");
  const auto& input=*kpm::option_block(get_options(), "optics");
  const auto solver=kpm::grouped_options(input, "Solver", {
      "method", "num_moments", "num_random_vectors", "seed", "block_size", "workspace_mb",
      "fermi_num_random_vectors", "fermi_max_lanczos_steps", "fermi_tolerance",
      "fermi_density_tolerance", "tbpm_broadening_eV", "tbpm_time_step_fs"});
  const auto cache=kpm::grouped_options(input, "cache", {"save_cache", "load_cache_from"});
  // Accept IAI at module scope as well as in optics.k_integration. Import only
  // its optical controls; wedge/GMP methods belong to the fixed grid.
  // Explicit optics.k_integration entries override the module-level IAI defaults.
  const auto* module_sampling=kpm::option_block(get_options(),"k_integration");
  const ModelOptions empty_sampling;
  const bool module_iai=!_gamma_point_calculation && module_sampling &&
      module_sampling->get_option("method",std::string("wedge"))=="iai";
  const auto sampling=kpm::inherited_options(module_iai?*module_sampling:empty_sampling,
      _gamma_point_calculation ? nullptr : kpm::option_block(input,"k_integration"),
      {"method","relative_tolerance","max_k_points","max_depth","refinement_target"});
  const auto sampling_method=sampling.get_option("method",std::string("fixed"));
  if(sampling_method!="fixed" && sampling_method!="iai")
    throw InitFailedException("optics.k_integration.method must be fixed or iai.");
  _optics.adaptive_k=sampling_method=="iai";
  _optics.k_tolerance=sampling.get_option("relative_tolerance",0.02);
  _optics.k_max_points=sampling.get_option("max_k_points",4096);
  _optics.k_max_depth=sampling.get_option("max_depth",12);
  _optics.k_refinement_target=sampling.get_option("refinement_target",
      std::string((_plot_optical_absorption || _plot_optical_gain)?"band_edge":"all"));
  if(_optics.k_refinement_target!="band_edge" && _optics.k_refinement_target!="all")
    throw InitFailedException("optics.k_integration.refinement_target must be band_edge or all.");
  if(_optics.adaptive_k && _optics.k_refinement_target=="band_edge" &&
      !(_plot_optical_absorption || _plot_optical_gain))
    throw InitFailedException("IAI band_edge refinement requires optical_absorption or optical_gain.");
  if(!std::isfinite(_optics.k_tolerance) || _optics.k_tolerance<1e-8 || _optics.k_tolerance>=1 ||
      _optics.k_max_points<343 || _optics.k_max_points>10000000 ||
      _optics.k_max_depth<1 || _optics.k_max_depth>24)
    throw InitFailedException("Invalid optical IAI tolerance/work limits: tolerance in [1e-8,1), max_k_points >= 343, max_depth in [1,24].");
  if(_optics.adaptive_k && _plot_optical_transitions)
    throw InitFailedException("Optical IAI currently integrates photon spectra. Use fixed k_integration for optical_transitions.");
  const auto read_window=[&](const std::string& name,std::array<double,2>& target){
    std::vector<double> v;input.get_option(name,v);
    if(v.size()!=2 || !std::isfinite(v[0]) || !std::isfinite(v[1]) || v[0]>=v[1])
      throw InitFailedException("KPM optics "+name+" requires two finite increasing energies (eV).");
    std::copy(v.begin(),v.end(),target.begin());
  };
  read_window("valence_window",_optics.valence);read_window("conduction_window",_optics.conduction);
  read_window("photon_energy_window",_optics.photon);
  if(_optics.valence[1]>_optics.conduction[0] || _optics.photon[0]<=0 ||
      !std::isfinite(_optics.valence[1]-_optics.valence[0]) ||
      !std::isfinite(_optics.conduction[1]-_optics.conduction[0]) ||
      !std::isfinite(_optics.photon[1]-_optics.photon[0]))
    throw InitFailedException("KPM optics requires disjoint ordered valence/conduction windows and positive photon energies.");
  if(_plot_spontaneous_emission && _optics.valence[1]>=_optics.conduction[0])
    throw InitFailedException("KPM spontaneous emission requires a positive separation between the valence and conduction windows, lying inside the band gap.");
  const auto pol=input.get_option("polarization",std::string("isotropic"));
  if(pol!="isotropic") {
    std::vector<double> v;input.get_option("polarization",v);
    double norm=0;
    for(double x:v)norm+=x*x;
    if(v.size()!=3 || !std::isfinite(norm) || norm<=0)
      throw InitFailedException("KPM optics polarization must be isotropic or a nonzero real three-vector.");
    _optics.isotropic=false;
    for(int a=0;a<3;++a)_optics.polarization[a]=v[a]/std::sqrt(norm);
  }
  _optics.method=solver.get_option("method",std::string("auto"));
  if(_optics.method=="auto")_optics.method=_plot_optical_transitions?"two_energy":"fastcheb";
  if(_optics.method!="two_energy" && _optics.method!="fastcheb" && _optics.method!="tbpm")
    throw InitFailedException("optics.Solver.method must be auto, two_energy, fastcheb or tbpm.");
  if((_optics.method=="fastcheb" || _optics.method=="tbpm") && _plot_optical_transitions)
    throw InitFailedException("fastcheb/tbpm compute photon spectra. Use method=two_energy for optical_transitions.");
  if(_optics.method=="tbpm" && _optics.adaptive_k)
    throw InitFailedException("method=tbpm currently requires fixed optical k_integration; use optics.k_integration.method = fixed.");
  _optics.tbpm_broadening=solver.get_option("tbpm_broadening_eV",0.0);
  _optics.tbpm_time_step=solver.get_option("tbpm_time_step_fs",0.0);
  if(!std::isfinite(_optics.tbpm_broadening) || _optics.tbpm_broadening<0 ||
      !std::isfinite(_optics.tbpm_time_step) || _optics.tbpm_time_step<0)
    throw InitFailedException("TBPM broadening/time step must be finite and nonnegative (0 = automatic).");
  if(_optics.method!="tbpm" && (solver.find_option("tbpm_broadening_eV") || solver.find_option("tbpm_time_step_fs")))
    throw InitFailedException("TBPM propagation options require method = tbpm.");
  _optics.moments=solver.get_option("num_moments",_optics.moments);
  _optics.probes=solver.get_option("num_random_vectors",_optics.probes);
  _optics.seed=solver.get_option("seed",_seed);
  _optics.photon_points=input.get_option("num_photon_energy_points",_optics.photon_points);
  _optics.block_auto=solver.get_option("block_size",std::string("auto"))=="auto";
  _optics.workspace_auto=solver.get_option("workspace_mb",std::string("auto"))=="auto";
  _optics.block_size=_optics.block_auto?0:solver.get_option("block_size",32);
  _optics.workspace_mb=_optics.workspace_auto?0:solver.get_option("workspace_mb",512.0);
  _optics.temperature=input.get_option("temperature",_optics.temperature);
  _optics.refractive_index=input.get_option("refractive_index",1.0);
  _optics.save_cache=cache.get_option("save_cache",std::string("none"));
  _optics.load_cache_from=cache.get_option("load_cache_from",std::string());
  if(_optics.moments<2 || _optics.moments>46340 || _optics.probes<1 || _optics.seed<=0 ||
      _optics.photon_points<2 || _optics.photon_points==std::numeric_limits<int>::max() || (!_optics.block_auto && _optics.block_size<1) || !std::isfinite(_optics.workspace_mb) || (!_optics.workspace_auto && _optics.workspace_mb<=0) ||
      !std::isfinite(_optics.temperature) || _optics.temperature<0 ||
      !std::isfinite(_optics.refractive_index) || _optics.refractive_index<=0)
    throw InitFailedException("Invalid KPM optics moments, probes, seed, grid, workspace, temperature or refractive index.");
  std::vector<int> bins{2*_optics.moments,2*_optics.moments};
  if(input.find_option("num_energy_bins")) {
    bins.clear();input.get_option("num_energy_bins",bins);
    if(bins.size()==1)bins.push_back(bins.front());
  }
  if(bins.size()!=2 || bins[0]<2 || bins[1]<2)
    throw InitFailedException("KPM optics num_energy_bins requires one or two integers >= 2.");
  _optics.initial_bins=bins[0];_optics.final_bins=bins[1];
  if(_optics.save_cache!="none" && _optics.save_cache!="overwrite" && _optics.save_cache!="append")
    throw InitFailedException("KPM optics save_cache must be none, overwrite or append.");
  const bool occupations=_plot_optical_absorption || _plot_spontaneous_emission || _plot_optical_gain;
  const bool eq=input.find_option("fermi_energy"),ec=input.find_option("electron_quasi_fermi_energy"),
      ev=input.find_option("valence_quasi_fermi_energy");
  if((eq && (ec || ev)) || ec!=ev)
    throw InitFailedException("Set optics fermi_energy OR both electron_quasi_fermi_energy and valence_quasi_fermi_energy.");
  _optics.auto_fermi=eq && input.get_option("fermi_energy",std::string())=="auto";
  _optics.ground_state=!eq && !ec;
  if(eq && !_optics.auto_fermi)_optics.mu_v=_optics.mu_c=input.get_option("fermi_energy",0.0);
  _optics.ionized_doping=input.get_option("ionized_doping",0.0);
  _optics.fermi_probes_explicit=solver.find_option("fermi_num_random_vectors");
  _optics.fermi_probes=solver.get_option("fermi_num_random_vectors",_optics.probes);
  _optics.fermi_max_steps=solver.get_option("fermi_max_lanczos_steps",512);
  _optics.fermi_tolerance=solver.get_option("fermi_tolerance",1e-6);
  _optics.density_tolerance=solver.get_option("fermi_density_tolerance",1e-3);
  if(!std::isfinite(_optics.ionized_doping) || _optics.fermi_probes<1 ||
      _optics.fermi_max_steps<16 || _optics.fermi_max_steps>4096 ||
      !std::isfinite(_optics.fermi_tolerance) || _optics.fermi_tolerance<=0 ||
      !std::isfinite(_optics.density_tolerance) || _optics.density_tolerance<=0 || _optics.density_tolerance>=1)
    throw InitFailedException("Invalid optics automatic Fermi settings.");
  if(!_optics.auto_fermi && input.find_option("ionized_doping"))
    throw InitFailedException("optics.ionized_doping is used only with fermi_energy = auto.");
  if(_optics.auto_fermi && _optics.valence[1]>=_optics.conduction[0])
    throw InitFailedException("Automatic Fermi requires a positive VB/CB separator inside an empty gap.");
  if(_optics.auto_fermi && _optics.temperature>0 && kb_ev*_optics.temperature==0)
    throw InitFailedException("Automatic Fermi temperature is below the floating-point range.");
  if(_optics.auto_fermi && _optics.temperature==0 && _optics.ionized_doping!=0)
    throw InitFailedException("Automatic Fermi with ionized doping requires positive temperature.");
  if(ec) {
    _optics.mu_c=input.get_option("electron_quasi_fermi_energy",0.0);
    _optics.mu_v=input.get_option("valence_quasi_fermi_energy",0.0);
  }
  if(!std::isfinite(_optics.mu_v) || !std::isfinite(_optics.mu_c))
    throw InitFailedException("KPM optics chemical potentials must be finite (eV).");
  if(occupations && !input.find_option("refractive_index"))
    throw InitFailedException("KPM optics requires refractive_index for absorption, gain and spontaneous emission.");
}

void Kpm::solve_optics()
{
  const auto& comm=_hamiltonian->get_communicator();
  const bool root=comm.rank()==0;
  auto& o=_optics;
  const int channels=o.isotropic?3:1;
  const bool fastcheb=o.method=="fastcheb",tbpm=o.method=="tbpm";
  const bool photon_solver=fastcheb || tbpm;
  const bool adaptive=o.adaptive_k,photon_output=photon_solver || adaptive;
  kpm::AdaptiveK::Result adaptive_result;
  std::size_t adaptive_evaluations=0,adaptive_hits=0;
  int adaptive_restarts=0;
  std::unique_ptr<OpticalEdgeRefinement> edge_refinement;
  std::size_t live_frame=0;
  const bool need_net=_plot_optical_absorption || _plot_optical_gain;
  const auto directory=get_output_directory();
  const auto started=std::chrono::steady_clock::now();
  const bool mpi_possible=kpm::MpiTasks::eligible(comm,_moment_ranks);
  if(root && comm.size()>1 && !mpi_possible)
    Messages::info("KPM optical MPI task queue unavailable: needs multiple distinct workers and MPI_THREAD_FUNNELED; using provider root.");
  std::shared_ptr<MpiOpticalWorker> mpi_state;
  std::unique_ptr<kpm::MpiTasks> mpi_queue;
  const auto on_root=[&](const auto& operation){
    if(mpi_queue){mpi_queue->root_operation(operation);return;}
    std::string failure;
    if(root)try{operation();}catch(const std::exception& e){failure=e.what();}
    comm.broadcast(failure);
    if(!failure.empty())throw SolveFailedException(failure);
  };
  double volume=0;
  on_root([&]{
    if(adaptive) {
      if(std::filesystem::exists(directory+"/kpm_optics_iai.stop"))
        throw std::runtime_error("Remove kpm_optics_iai.stop before starting a new IAI run.");
      std::ofstream progress(directory+"/kpm_optics_iai_progress.dat");
      if(!progress)throw std::runtime_error("Cannot write kpm_optics_iai_progress.dat.");
      progress.exceptions(std::ios::badbit|std::ios::failbit);
      progress<<"# Snapshots contain complete rules; rows are appended after all live files are replaced.\n"
          <<"# onset is a resolution-limited optical proxy; nan means unresolved.\n"
          <<"# columns: frame restart refinements evaluations active_k elapsed_s onset_eV resolution_eV onset_shift_eV near_edge_change near_edge_error edge_aux_error target_error_ratio edge_stable frontier_eV finished converged stage\n";
      progress.close();
    }
    if(o.workspace_auto) {
      // Photon records are small. Two-energy retains one working table and
      // up to three accumulated weights; reserve these before choosing RAM.
      const double reserved=photon_solver?8.0*(o.photon_points+1)*4:
          8.0*o.moments*o.moments*4+8.0*o.initial_bins*o.final_bins*3;
      o.workspace_mb=kpm::optical_workspace_mb(reserved);
      if(_use_gpu) {
        const double free_mb=kpm_optical_gpu_memory_mb();
        if(!(free_mb>0))throw std::runtime_error("Cannot query free CUDA memory for automatic optical workspace.");
        o.workspace_mb=std::min(o.workspace_mb,0.5*free_mb);
      }
      if(!(o.workspace_mb>0) || !std::isfinite(o.workspace_mb))
        throw std::runtime_error("Insufficient memory headroom for optical output and recurrence storage.");
    }
    std::ostringstream plan;
    plan<<"KPM optics workspace = "<<std::setprecision(6)<<o.workspace_mb<<" MiB ("
        <<(o.workspace_auto?"automatic":"explicit")<<"); block size = "
        <<(o.block_auto?"automatic":std::to_string(o.block_size))<<".";
    Messages::info(plan.str());
    const auto* structure=_hamiltonian->get_atomistic_structure();
    const auto* sampling=kspace_structure();
    if(!structure || !sampling)throw std::runtime_error("KPM optics requires an Atomistic lattice.");
    const auto& cell=structure->get_lattice_vectors();
    const auto& sampled_cell=sampling->get_lattice_vectors();
    for(int a=0;a<3;++a) {
      if(!structure->is_periodic(a))throw std::runtime_error("KPM optics currently requires full 3D periodicity.");
      if((cell[a]-sampled_cell[a]).norm()>1e-10*std::max(1.0,cell[a].norm()))
        throw std::runtime_error("KPM optics sampling lattice must match the Hamiltonian lattice.");
    }
    volume=std::abs(cell[0]*cell[1].cross(cell[2]))*1e-30; // Atomistic lengths are angstrom.
    if(!std::isfinite(volume) || volume<=0)throw std::runtime_error("Invalid KPM optics cell volume.");
    std::ostringstream cell_volume;
    cell_volume<<"KPM optics physical cell volume = "<<std::setprecision(12)<<volume*1e27
        <<" nm^3; optical normalization uses this volume and normalized k weights.";
    Messages::info(cell_volume.str());
    Messages::info(std::string(tbpm?"KPM optics: TBPM Chebyshev propagation with Gaussian time window; polarization = ":
        (fastcheb?"KPM optics: experimental FastCheb photon contraction; polarization = ":
        "KPM optics: two-energy Jackson KPM; polarization = "))+
        (o.isotropic?"isotropic":"selected")+"; spatial symmetry reduction disabled.");
    if(o.photon[0]<o.conduction[0]-o.valence[1] || o.photon[1]>o.conduction[1]-o.valence[0])
      Messages::info(tbpm?"KPM TBPM: Gaussian/window-filter tails can extend beyond the supplied initial/final window differences.":
          "KPM optics: photon energies outside the supplied initial/final window differences have zero contribution from these windows.");
    if(o.ground_state)Messages::info("KPM optics occupation: filled VB / empty CB; no Fermi solve; spontaneous emission is zero.");
    if((need_net || _plot_spontaneous_emission) && !o.ground_state) {
      kpm::progress(tbpm?"KPM optics: populations applied before Gaussian time-window broadening.":
          "KPM optics: populations applied to interband transitions before Jackson broadening.");
      if(_plot_spontaneous_emission && o.mu_c==o.mu_v)Messages::info("KPM emission: equilibrium thermal emission (one Fermi level); no carrier injection is assumed.");
    }
    if(_plot_spontaneous_emission)Messages::info(o.isotropic ?
        "KPM optics emission: isotropic average; output is integrated over emission directions and polarizations." :
        "KPM optics emission: selected real polarization; output is differential per solid angle and polarization.");
  });
  std::array<libMesh::RealVectorValue,3> reciprocal;
  const auto make_adaptive_point=[&](const kpm::AdaptiveK::Point& fraction){
    const auto cartesian=reciprocal[0]*fraction[0]+reciprocal[1]*fraction[1]+reciprocal[2]*fraction[2];
    return KPoint{libMesh::Point(cartesian),libMesh::Point(fraction[0],fraction[1],fraction[2]),1.0};
  };
  if(adaptive) {
    const auto& cell=_hamiltonian->get_atomistic_structure()->get_lattice_vectors();
    const double factor=20*pi/(cell[0]*cell[1].cross(cell[2])); // angstrom -> nm^-1
    reciprocal={cell[1].cross(cell[2])*factor,cell[2].cross(cell[0])*factor,cell[0].cross(cell[1])*factor};
    on_root([&]{
      Messages::info("KPM optics k_integration: experimental nested IAI, embedded G3/K7; persistent global refinement; common probes; broadened auxiliary spectra.");
      Messages::info("KPM IAI tolerance controls k quadrature of the finite-M, finite-probe spectra; converge moments, probes and energy bins separately.");
      Messages::info("KPM IAI refinement target: "+o.k_refinement_target+
          "; live spectra: *_live.dat; progress: kpm_optics_iai_progress.dat.");
      if(o.k_refinement_target=="band_edge")
        Messages::info("KPM IAI: track an estimated optical onset; require three stable refinements and small primary/auxiliary edge errors before extending to higher photon energies. The onset proxy is not an eigenvalue band gap.");
      if(o.auto_fermi && o.temperature>0)
        Messages::info("KPM IAI: automatic Fermi uses the independently configured fixed k-grid; its k convergence remains separate.");
    });
  }
  std::vector<Tetrahedron> unused;
  std::vector<KPoint> points;
  if(!adaptive || (o.auto_fermi && o.temperature>0))points=build_k_grid(unused,true,"optics");
  else {
    // A cheap bounds prepass, not the optical quadrature. Newly sampled bounds
    // are checked too; an expansion restarts ALL spectra on the new scale.
    for(double x:{-0.5,0.0,0.5})for(double y:{-0.5,0.0,0.5})for(double z:{-0.5,0.0,0.5})
      points.push_back(make_adaptive_point({x,y,z}));
  }
  if(points.empty())throw SolveFailedException("KPM optics k-grid is empty.");
  Tables densities;
  double weight_sum=0;
  on_root([&]{
    for(const auto& p:points) {
      if(!std::isfinite(p.weight) || p.weight<=0)throw std::runtime_error("KPM optics requires positive integration weights.");
      weight_sum+=p.weight;
    }
    if(!std::isfinite(weight_sum) || weight_sum<=0)throw std::runtime_error("Invalid KPM optics quadrature normalization.");
    const auto count=std::uint64_t(o.initial_bins)*o.final_bins;
    if(count>std::numeric_limits<std::size_t>::max()/sizeof(double))throw std::runtime_error("Optical energy grid is too large.");
    Messages::info(std::string(adaptive?"KPM IAI bounds/Fermi prepass k-points: ":"KPM optics integration k-points: ")+std::to_string(points.size())+
        (tbpm?"; window filter order count = ":"; Jackson order count = ")+std::to_string(o.moments)+".");
  });

  if(o.auto_fermi && o.temperature==0)solve_equilibrium_fermi(points,volume,weight_sum,0,1);

  // At positive T the required directions are independent of the Fermi level.
  // Solve neutrality after establishing a shared energy scale below.
  const bool filled=o.ground_state || (o.temperature==0 && o.mu_v>o.valence[1] && o.mu_c<o.conduction[0]);
  const bool no_reverse=filled || (o.temperature==0 && (o.mu_v>o.valence[1] || o.mu_c<o.conduction[0]));
  const std::array<bool,3> need{{_plot_optical_transitions || (need_net && filled),
      need_net && !filled,(_plot_spontaneous_emission || need_net) && !no_reverse}};
  const bool reconstruct_net=need_net && need[forward_index] && (adaptive || !_plot_spontaneous_emission);
  on_root([&]{
    for(int kind=0;kind<3;++kind)if(need[kind] && (kind!=reverse_index || !reconstruct_net || _plot_spontaneous_emission))
      densities[kind].assign(photon_solver?std::size_t(o.photon_points)+1:std::size_t(o.initial_bins)*o.final_bins,0);
  });
  // Assembly stays collective; independent numeric records may run on MPI workers.
  bool common=false;
  double common_center=0,common_half=0;
  double required_lower=0,required_upper=0;
  int expand_bounds=0;
  const auto read_h=[&](const libMesh::Point& k,OpticalMatrix& h,kpm::Fingerprint& hash,double& center,double& half,bool scale=true){
    std::vector<int> rows,cols;std::vector<Complex> values;
    const int n=assemble_csr(k,rows,cols,values);
    on_root([&]{h=full_matrix(n,rows,cols,values);hash=kpm::Fingerprint();hash_matrix(hash,h);
      const auto local=optical_bounds(h);
      center=common?common_center:local.first;half=common?common_half:local.second;
      if(common && std::abs(local.first-center)+local.second>half*(1+1e-12)) {
        if(!adaptive)throw std::runtime_error("Optical spectral bounds changed after prepass.");
        required_lower=std::min(center-half,local.first-local.second);
        required_upper=std::max(center+half,local.first+local.second);expand_bounds=1;
      }
      if(scale && !expand_bounds)scale_hamiltonian(h,center,half);});
    if(adaptive) {
      comm.broadcast(expand_bounds);
      if(expand_bounds)throw kpm::AdaptiveK::BoundsChanged{};
    }
  };
  const auto read_operator=[&](const libMesh::Point& k,int channel,int expected_dimension,OpticalMatrix& matrix){
    on_root([&]{matrix=OpticalMatrix();});
    for(int axis=0;axis<3;++axis) {
      const double component=o.isotropic?(axis==channel?1.0:0.0):o.polarization[axis];
      if(component==0)continue;
      ModelOptions options;options.set_option("P_matrix",true);options.set_option("poldir",axis+1);
      options.set_option("sparse_format",std::string("upper"));
      std::vector<int> rows,cols;std::vector<Complex> values;
      const int n=assemble_csr(k,rows,cols,values,&options);
      on_root([&]{
        if(n!=expected_dimension)throw std::runtime_error("P-matrix dimension differs from H.");
        add_matrix(matrix,full_matrix(n,rows,cols,values),component*ev_j*1e-10/hbar);
      });
    }
  };
  const auto restore_h=[&]{
    std::vector<int> rows,cols;std::vector<Complex> values;
    assemble_csr(points.back().cartesian,rows,cols,values);
  };
  struct Source {
    std::string path;
    bool previous=false;
    std::unique_ptr<kpm::MomentFileReader> reader;
  };
  std::vector<Source> sources;
  kpm::MomentFileConfig config{};
  const auto cache_path=directory+(adaptive?
      (fastcheb?"/kpm_optics_iai_fastcheb_cache.bin":"/kpm_optics_iai_cache.bin"):
      (tbpm?"/kpm_optics_tbpm_cache.bin":(fastcheb?"/kpm_optics_fastcheb_cache.bin":"/kpm_optics_cache.bin")));
  bool saving=o.save_cache!="none";
  std::unique_ptr<kpm::MomentFileLock> lock;
  std::unique_ptr<kpm::MomentFileWriter> writer;
  OpticalHistory history;
  std::unique_ptr<kpm::FastCheb> fast_transform;
  std::unique_ptr<kpm::Tbpm> tbpm_transform;
  std::unique_ptr<CpuTwoEnergyGrid> cpu_grid;
  std::unique_ptr<kpm::FastCheb> guide_transform;
  OpticalHistory guide_history;
  auto guide_options=o;
  int guide_batch=1;
  double guide_history_budget=0;
  Tables guide_sums;
  bool guide_gpu=false;
  std::vector<double> guide_ai,guide_af;
  int fast_batch=1;
  double history_budget=0;
  std::set<kpm::MomentKey> stored;
  const auto disable_cache=[&](const std::string& reason){
    // Stop saving; complete journal records remain readable after an I/O failure.
    writer.reset();lock.reset();stored.clear();saving=false;
    Messages::info("WARNING: KPM optics cache saving disabled: "+reason+
        "; committed cache records retained; optical calculation and spectrum output continue.");
  };
  std::vector<double> moments;
  const auto save_optical_record=[&](const kpm::MomentKey& key,const kpm::MomentFileRecord& record,
      const std::vector<double>& values) {
    if(!writer || stored.count(key))return;
    try {
      kpm::timed_cache([&]{writer->append(key,record,values);});stored.insert(key);
    }catch(const kpm::CacheIoError& e){disable_cache(e.what());}
  };
  std::size_t reused=0,computed=0;
  std::array<std::unique_ptr<kpm::OccupationFilters>,3> filters;
  double relative_emission_mass=0;
  bool has_emission_operator=false;
  int dimension=0,tile=1;
  double minimum_resolution=std::numeric_limits<double>::infinity(),maximum_resolution=0;
  if(adaptive && !need[bare_index] && !need[forward_index] && !need[reverse_index])
    adaptive_result.converged=true; // Analytically empty occupations need no quadrature.
  if(need[bare_index] || need[forward_index] || need[reverse_index]) {
    try {
      // Establish the provider dimension before opening caches. This preflight
      // does not evaluate moments. A cached validation point can differ from the
      // requested grid, so it must be assembled explicitly.
      OpticalMatrix preflight;kpm::Fingerprint unused_hash;double center=0,half=0;
      read_h(points.front().cartesian,preflight,unused_hash,center,half,false);
      dimension=root?preflight.n:0;
      comm.broadcast(dimension);
      // P assembly uses the provider's current k, so a bounds sweep or cache
      // validation must be followed by a fresh H at the first requested point.
      bool refresh_first=false;
      if(points.size()>1) {
        // Use the same polynomial scale for all k and all Lanczos refinements.
        std::array<double,2> bounds{center-half,center+half};
        refresh_first=true;
        preflight=OpticalMatrix();
        for(std::size_t k=1;k<points.size();++k) {
          std::vector<int> rows,cols;std::vector<Complex> values;
          const int n=assemble_csr(points[k].cartesian,rows,cols,values);
          on_root([&]{
            if(n!=dimension)throw std::runtime_error("Optical dimension changed during bounds sweep.");
            const auto range=optical_bounds(full_matrix(n,rows,cols,values));
            bounds[0]=std::min(bounds[0],range.first-range.second);
            bounds[1]=std::max(bounds[1],range.first+range.second);
          });
        }
        on_root([&]{
          common_center=center=0.5*bounds[0]+0.5*bounds[1];
          common_half=half=std::max(center-bounds[0],bounds[1]-center);
          if(!(half>0) || !std::isfinite(half))throw std::runtime_error("Invalid shared optical interval.");
          common=true;
          Messages::info("KPM optics: shared spectral bounds, one reconstruction per requested weight.");
        });
      }
      if(o.auto_fermi && o.temperature>0)solve_equilibrium_fermi(points,volume,weight_sum,center,half);
      const auto prepare_scale=[&]{on_root([&]{
        if(!refresh_first)scale_hamiltonian(preflight,center,half);
        kpm::Fingerprint system;
        const std::string version=tbpm?"KPM-optics-tbpm-gaussian-window-squared":
            (fastcheb?"KPM-optics-fastcheb-bin-overlap":"KPM-optics-projected-Jackson");
        if(common){system.add(common_center);system.add(common_half);}
        system.add(o.valence[1]);system.add(o.conduction[0]);
        if(photon_solver) {
          system.add(o.moments);
          if(fastcheb){system.add(o.initial_bins);system.add(o.final_bins);}
          if(tbpm){system.add(o.tbpm_broadening);system.add(o.tbpm_time_step);}
          for(double e:o.valence)system.add(e);
          for(double e:o.conduction)system.add(e);
          for(double e:o.photon)system.add(e);
          system.add(o.photon_points);
        }
        system.append(version.data(),version.size());
        if(adaptive) {
          const std::string probes="IAI-common-probes";
          system.append(probes.data(),probes.size());
        }
        system.add(o.isotropic);
        for(double p:o.polarization)system.add(p);
        const auto* structure=_hamiltonian->get_atomistic_structure();
        const auto& cell=structure->get_lattice_vectors();
        for(int a=0;a<3;++a)for(int b=0;b<3;++b)system.add(cell[a](b));
        for(const auto& atom:structure->get_structure_atoms()) {
          const auto specie=atom.get_specie().get_string();
          system.append(specie.data(),specie.size()+1);system.add(atom.get_type());system.add(atom.get_label());
          for(int a=0;a<3;++a)system.add(atom.get_position()(a));
        }
        {
          config={system.value(),o.seed,0,0,photon_solver?o.photon_points+1:o.moments*o.moments,o.probes,_use_gpu?1:0,dimension};
          if(!tbpm) {
          const double budget=o.workspace_mb*1024*1024/sizeof(Complex);
          tile=o.block_auto?std::min(o.moments,256):std::min(o.block_size,o.moments);
          if(o.block_auto) {
            const double per_column=sizeof(Complex)*double(dimension)*(_use_gpu?3:1);
            // Amortize GEMM/launch overhead without making a recurrence tile
            // consume more than one quarter of the selected workspace.
            const int fit=int(std::min(double(o.moments),std::floor(o.workspace_mb*262144.0/per_column)));
            tile=std::min(o.moments,std::max(1,std::min(_use_gpu?1024:256,fit)));
          }
          const auto required=[&](int b){return (_use_gpu?(7.0+3.0*b):(6.0+b))*dimension;};
          while(tile>1 && required(tile)>budget)--tile;
          if(required(tile)>budget)throw std::runtime_error("optics workspace_mb cannot hold even one recurrence tile; increase it.");
          history_budget=(budget-required(tile))*sizeof(Complex);
          std::ostringstream message;
          message<<"KPM optics storage: H dimension = "<<dimension<<", probes = "<<o.probes<<", tile = "<<tile
              <<", temporary history = "<<std::setprecision(5)<<16.0*dimension*o.moments/(1024*1024*1024)
              <<" GiB (reused per probe, host backing only when needed).";
          if(!fastcheb)Messages::info(message.str());
          if(fastcheb) {
            history_budget=0.25*o.workspace_mb*1048576.0;
            if(16.0*dimension*8>history_budget)
              throw std::runtime_error("optics.workspace_mb cannot hold FastCheb recurrence vectors; increase it.");
            fast_batch=std::max(1,int(std::min(double(o.probes),
                std::floor(history_budget/(16.0*dimension*(2.0*o.moments+8))))));
            if(fast_batch>std::numeric_limits<int>::max()/2/dimension)
              throw std::runtime_error("FastCheb probe batch dimension exceeds 32 bits.");
            auto fft_options=o;fft_options.workspace_mb*=0.75;
            fast_transform=std::make_unique<kpm::FastCheb>(fft_options,center,half,dimension*fast_batch,_use_gpu);
            std::ostringstream fast;
            fast<<"KPM FastCheb: common energy step = "<<std::setprecision(12)<<fast_transform->step()
                <<" eV; FFT workers = "<<fast_transform->workers()<<"; probe batch = "<<fast_batch
                <<"; host history capacity = "<<32.0*dimension*fast_batch*o.moments/(1024*1024*1024)<<" GiB"
                <<"; recurrence = "<<(_use_gpu?"CUDA":"CPU")
                <<", projection = "<<fast_transform->projection()
                <<", FFT/correlation = "<<(_use_gpu?"CUDA/cuFFT":"CPU")<<"; no two-energy moment table."
                <<" Bin averages use exact interval overlaps; converge num_energy_bins separately.";
            Messages::info(fast.str());
          }
          if(adaptive) {
            guide_options=o;guide_options.method="fastcheb";
            guide_options.moments=std::min(64,o.moments);
            guide_options.initial_bins=std::min(64,o.initial_bins);
            guide_options.final_bins=std::min(64,o.final_bins);
            guide_options.photon_points=17;
            guide_options.workspace_mb=0.02*o.workspace_mb;
            guide_history_budget=0.25*guide_options.workspace_mb*1048576.0;
            if(16.0*dimension*8>guide_history_budget)
              throw std::runtime_error("optics.workspace_mb is too small for the IAI auxiliary recurrence.");
            guide_batch=std::max(1,int(std::min(double(o.probes),
                std::floor(guide_history_budget/(16.0*dimension*(2.0*guide_options.moments+8))))));
            if(guide_batch>std::numeric_limits<int>::max()/2/dimension)
              throw std::runtime_error("IAI auxiliary probe batch dimension exceeds 32 bits.");
            auto guide_fft=guide_options;guide_fft.workspace_mb*=0.75;
            guide_gpu=!mpi_possible && _use_gpu && fastcheb && dimension<=64 && o.save_cache=="none" && o.load_cache_from.empty();
            guide_transform=std::make_unique<kpm::FastCheb>(guide_fft,center,half,dimension*guide_batch,guide_gpu);
            if(guide_gpu)fast_transform->gpu_data(true,true)->auxiliary=guide_transform->gpu_data(true,true);
            if(!fastcheb) {
              guide_ai=integrated_basis(guide_options.moments,guide_options.initial_bins,o.valence,center,half);
              guide_af=integrated_basis(guide_options.moments,guide_options.final_bins,o.conduction,center,half);
            }
            // CPU batches and small-H CUDA FastCheb reuse their histories.
            // Full two-energy tables supply the retained low-order block.
            // Remaining streaming paths use a short CPU guide recurrence.
            for(int kind=0;kind<3;++kind)if(need[kind])guide_sums[kind].assign(18,0);
          }
          }
          if(tbpm) {
            tbpm_transform=std::make_unique<kpm::Tbpm>(o,center,half);
            const auto& d=tbpm_transform->data();
            std::ostringstream line;line<<"KPM TBPM: sigma = "<<std::setprecision(12)<<d.sigma
                <<" eV; time step = "<<d.dt*0.6582119569509067<<" fs; time samples = "<<d.steps
                <<"; maximum |time| = "<<(d.steps-1)*d.dt*0.6582119569509067
                <<" fs; propagator orders = "<<d.orders<<"; FFT size = "<<d.fft_size
                <<"; H dimension = "<<dimension
                <<"; propagation H-vector applications/probe/record = "<<4LL*(d.steps-1)*(d.orders-1)
                <<"; propagation = "<<(_use_gpu?(dimension<=64?"CUDA fused small-H":"CUDA Graph CSR"):"CPU OpenMP")
                <<"; Fourier = "<<(_use_gpu?"cuFFT":"CPU radix-2")
                <<"; both time directions; no vector history or two-energy table.";
            Messages::info(line.str());
            Messages::info("KPM TBPM: num_moments controls Jackson window filters and automatic sigma; num_energy_bins is unused. Finite-M/time-window spectra differ from two_energy/FastCheb.");
          }
          if(o.temperature==0 && !filled)Messages::info("KPM optics: T=0 steps use Jackson polynomial filters. Check convergence in num_moments.");
        }
        if(saving)try {
          lock=std::make_unique<kpm::MomentFileLock>(adaptive?cache_path+".lock":
              directory+(tbpm?"/.kpm_optics_tbpm_cache.lock":(fastcheb?"/.kpm_optics_fastcheb_cache.lock":"/.kpm_optics_cache.lock")));
        }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
        if(o.save_cache=="append") {
          std::error_code error;
          const auto status=std::filesystem::symlink_status(cache_path,error);
          if(error && error!=std::errc::no_such_file_or_directory)
            disable_cache("cannot inspect '"+cache_path+"': "+error.message());
          else if(std::filesystem::exists(status) || std::filesystem::is_symlink(status))
            sources.push_back({cache_path,true,nullptr});
        }
        if(!o.load_cache_from.empty() && (sources.empty() ||
            std::filesystem::path(o.load_cache_from).lexically_normal()!=std::filesystem::path(cache_path).lexically_normal()))
          sources.push_back({o.load_cache_from,false,nullptr});
        for(auto& source:sources) {
          try {
            source.reader=std::make_unique<kpm::MomentFileReader>();kpm::timed_cache([&] { source.reader->open(source.path,config); });
            kpm::progress("KPM optics cache opened: "+source.path+"; records = "+std::to_string(source.reader->size()));
          }catch(const std::exception& e) {
            Messages::info("WARNING: KPM optics cache unusable: "+source.path+"; reason: "+cache_reason(e));
            source.reader.reset();if(source.previous)saving=false;
          }
        }
      });};
      prepare_scale();
      // All ranks participate in validation assembly, although readers live on root.
      unsigned int source_count=root?static_cast<unsigned int>(sources.size()):0;
      comm.broadcast(source_count);
      for(unsigned int s=0;s<source_count;++s) {
        std::vector<double> check;
        kpm::MomentFileRecord reference;
        on_root([&]{
          auto& source=sources[s];
          if(!source.reader || !source.reader->size())return;
          try {
            const auto pick=std::uint64_t(o.seed)%source.reader->size();std::size_t index=0;
            source.reader->for_each_record([&](const auto& key,const auto& record){
              if(index++!=pick)return;
              reference=record;
              if(key[6]<1 || key[6]>9)throw std::runtime_error("invalid optical cache record type");
              const auto channel=(key[6]-1)%3;
              if(!record.has_coordinates() || channel<0 || channel>=channels)
                throw std::runtime_error("invalid optical cache k-point or polarization channel");
              check={record.folded_k[0],record.folded_k[1],record.folded_k[2],double(channel)};
            });
          }catch(const std::exception& e) {
            Messages::info("WARNING: KPM optics cache unusable: "+source.path+"; reason: "+cache_reason(e));
            check.clear();source.reader.reset();if(source.previous)saving=false;
          }
        });
        comm.broadcast(check);
        if(check.empty())continue;
        refresh_first=true;preflight=OpticalMatrix();
        OpticalMatrix h,p;kpm::Fingerprint hash;double c=0,a=0;
        const libMesh::Point k(check[0],check[1],check[2]);
        read_h(k,h,hash,c,a);read_operator(k,int(check[3]),root?h.n:0,p);
        on_root([&]{
          hash_matrix(hash,p);
          auto& source=sources[s];
          if(reference.dimension!=dimension || h.n!=dimension || reference.hamiltonian!=hash.value() ||
              reference.center!=c || reference.half_width!=a) {
            Messages::info("WARNING: KPM optics cache unusable: "+source.path+
                "; reason: Hamiltonian dimension, H(k), optical operator or spectral bounds changed at the validation point.");
            source.reader.reset();if(source.previous)saving=false;
          }else Messages::info("KPM optics cache validated: "+source.path+"; records = "+
              std::to_string(source.reader->size())+"; one seeded k-point; H/P fingerprints match.");
        });
      }
      const auto prepare_cache=[&]{on_root([&]{
        if(!saving){lock.reset();return;}
        // Append only missing records in the unified release journal.
        const kpm::MomentFileReader* previous=nullptr;
        if(o.save_cache=="append")for(const auto& source:sources)
          if(source.previous && source.reader)previous=source.reader.get();
        if(!adaptive) {
        std::set<kpm::MomentKey> requested;
        for(const auto& point:points)for(int channel=0;channel<channels;++channel) {
          if(need[bare_index])requested.insert(optical_key(point.cartesian,channel));
          for(int kind=1;kind<3;++kind)if(need[kind])
            requested.insert(population_key(point.cartesian,channel,o,kind));
        }
        std::uint64_t records=0;
        for(const auto& key:requested)if(!previous || !previous->find(key))++records;
        const auto bytes=kpm::MomentFileWriter::bytes_for_records(config,records)+
            (previous?std::uint64_t(previous->size())*2*
                (kpm::cache_frame_header_bytes+8):0);
        std::error_code error;
        const auto space=std::filesystem::space(directory,error);
        if(!error) {
          std::ostringstream storage;
          storage<<"KPM optics cache storage: records = "<<records<<", additional storage = "
              <<std::setprecision(5)<<double(bytes)/(1024*1024*1024)<<" GiB upper bound, available = "
              <<double(space.available)/(1024*1024*1024)<<" GiB; incremental journal append.";
          Messages::info(storage.str());
          if(bytes>space.available) {
            disable_cache("insufficient free disk space for cache updates (needs "+
                std::to_string(bytes)+" bytes; available "+std::to_string(space.available)+" bytes)");
            return;
          }
        }else Messages::info("WARNING: KPM optics cache free-space check unavailable: "+error.message()+
            "; cache I/O failures will disable saving and preserve the old cache.");
        }else Messages::info("KPM IAI cache: journal grows with sampled nodes; complete records are checkpointed incrementally.");
        try {
          writer=kpm::timed_cache([&] { return std::make_unique<kpm::MomentFileWriter>(cache_path,config,previous); });
          if(previous)previous->for_each_record([&](const auto& key,const auto&){stored.insert(key);});
        }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
      });};
      prepare_cache();
      Tables sums;
      bool cpu_sum=false;
      struct DeviceSums {
        bool active=false;
        ~DeviceSums(){if(active)kpm_optical_gpu_end();}
      } device_sums;
      const auto prepare_sums=[&]{on_root([&]{
        if(!mpi_possible && !_use_gpu && !photon_solver && !writer && sources.empty() && CpuTwoEnergyGrid::eligible(o,dimension)) {
          try{cpu_grid=std::make_unique<CpuTwoEnergyGrid>(o,dimension,center,half);}
          catch(const std::bad_alloc&) {
            Messages::info("KPM optics: exact CPU grid workspace unavailable; using moment tables.");
          }
        }
        for(int kind=0;kind<3;++kind)if(need[kind])
          sums[kind].assign(cpu_grid?cpu_grid->size():config.orders,0);
        if(cpu_grid)Messages::info("KPM optics: exact CPU two-energy contraction on energy bins; no moment table, same finite-M quadrature.");
        const double all_probe_bytes=16.0*dimension*(double(o.moments)*(2.0*o.probes+1)+8.0*o.probes);
        cpu_sum=!mpi_possible && !_use_gpu && !photon_solver && !cpu_grid && !writer && sources.empty() &&
            all_probe_bytes<=o.workspace_mb*1048576.0;
        if(cpu_sum)Messages::info("KPM optics: accumulate CPU moments directly in weighted totals.");
        // Keep cache records byte-compatible. Device reduction is optional
        // and only used for fresh, weighted, resident two-energy runs.
        const double fused_bytes=16.0*dimension*o.probes*(2.0*o.moments+1+(dimension>64?4:0))+
            8.0*(double(config.orders)+o.probes);
        if(!mpi_possible && !adaptive && _use_gpu && !photon_solver && !writer && sources.empty() &&
            fused_bytes<=0.5*o.workspace_mb*1048576.0) {
          int mask=0;for(int kind=0;kind<3;++kind)if(need[kind])mask|=1<<kind;
          device_sums.active=kpm_optical_gpu_begin(config.orders,mask,o.workspace_mb)!=0;
          if(device_sums.active)
            Messages::info("KPM optics: accumulate weighted moments on CUDA; download totals once per weight.");
        }
      });};
      prepare_sums();
      if(mpi_possible) {
        mpi_state=std::make_shared<MpiOpticalWorker>();
        mpi_queue=std::make_unique<kpm::MpiTasks>(comm,_moment_ranks,_use_gpu,_gpu_ordinal,
            [state=mpi_state](kpm::MpiPacket& task){return state->run(task);},
            [state=mpi_state]{state->clear();});
        mpi_state->host_workers=mpi_queue->local_workers();
        if(root)Messages::info("KPM optics MPI: dynamic independent records across worker ranks; root owns output/cache.");
      }

      // A cached two-energy record needs its individual unweighted table.
      // Mode 3 batches recurrences, then contracts each record's history.
      const bool cache_tables=!photon_solver && (writer || !sources.empty());
      const int cpu_mode=cache_tables?3:(cpu_grid?2:(fastcheb?1:0));
      struct PendingOptical {
        OpticalMatrix h,p;
        const kpm::OccupationFilters* filter;
        std::int64_t seed,tag;
        int kind;
        double factor;
        kpm::MomentKey key;
        kpm::MomentFileRecord cache_record;
      };
      std::vector<PendingOptical> pending;
      int batch_capacity=1;
      std::size_t pending_bytes=0;
      const double queue_budget=(_use_gpu?0.1:0.05)*o.workspace_mb*1048576.0;
      struct BatchScope {
        bool active=false,gpu=false;
        void release(){if(active){if(gpu)kpm_optical_gpu_batch_release();else kpm_optical_cpu_batch_release();active=false;}}
        ~BatchScope(){release();}
      } batch_scope;
      batch_scope.gpu=_use_gpu;
      const auto update_mass=[&](const PendingOptical& job,double mean) {
        if(job.kind!=reverse_index || !_plot_spontaneous_emission)return;
        double norm_squared=0;for(const auto& v:job.p.values)norm_squared+=std::norm(v);
        if(norm_squared>0) {
          has_emission_operator=true;
          relative_emission_mass=std::max(relative_emission_mass,std::abs(mean)/norm_squared);
        }
      };
      const auto add_guide=[&](const PendingOptical& job,const std::vector<double>& values){
        kpm_optical_add(18,job.factor,values.data(),guide_sums[job.kind].data());
      };
      const auto serial_guide_values=[&](const OpticalMatrix& h,const OpticalMatrix& p,
          const kpm::OccupationFilters& filter,std::int64_t seed,std::int64_t tag,int kind,double factor){
        if(!adaptive || (!fastcheb && !cpu_grid) ||
            (filter.initial.size()==1 && filter.initial[0]==0) ||
            (filter.final.size()==1 && filter.final[0]==0))return;

        if(mpi_queue) {
          auto task=optical_mpi_packet(h,p,guide_options,filter,seed,tag,center,half,_use_gpu,false);
          mpi_queue->submit(std::move(task),[&,kind,factor](kpm::MpiPacket&& result) {
            if(result.reals.size()!=18)throw std::runtime_error("Invalid MPI adaptive guide size");
            kpm_optical_add(18,factor,result.reals.data(),guide_sums[kind].data());
          });
          return;
        }
        std::vector<double> values;std::array<char,512> error{};
        kpm::PhaseTimer optical_time(kpm::OpticalWall);
        const int status=fast_photon_record(*guide_transform,guide_history,directory,h,p,guide_options,
            filter,seed,guide_batch,guide_gpu,guide_history_budget,tag,values,error);
        if(status)throw std::runtime_error(error[0]?error.data():"IAI auxiliary spectrum failed.");
        kpm_optical_add(18,factor,values.data(),guide_sums[kind].data());
      };
      const auto serial_guide=[&](const PendingOptical& job){
        if(guide_gpu)add_guide(job,guide_transform->finish(moments[0]*o.probes,o.probes));
        else serial_guide_values(job.h,job.p,*job.filter,job.seed,job.tag,job.kind,job.factor);
      };
      const auto probe_seed=[&](const libMesh::Point& k,int channel){
        kpm::Fingerprint random;random.add(o.seed);
        if(adaptive)random.add(channel);
        else {const auto key=optical_key(k,channel);random.append(key.data(),sizeof(key));}
        return static_cast<std::int64_t>(random.value()&UINT64_C(0x7fffffffffffffff))|INT64_C(1);
      };
      const auto flush_records=[&]{
        if(mpi_queue)mpi_queue->finish();
        if(pending.empty())return;
        kpm::PhaseTimer optical_time(kpm::OpticalWall);
        std::vector<kpm::OpticalBatchRecord> records(pending.size());
        if(_use_gpu && cache_tables)moments.resize(config.orders);
        for(std::size_t j=0;j<pending.size();++j) {
          const auto& job=pending[j];auto& d=records[j];
          d.hr=job.h.rows.data();d.hc=job.h.columns.data();d.hv=job.h.values.data();
          d.pr=job.p.rows.data();d.pc=job.p.columns.data();d.pv=job.p.values.data();
          d.initial=job.filter->initial.data();d.final=job.filter->final.data();
          d.ni=int(job.filter->initial.size());d.nf=int(job.filter->final.size());
          d.kind=job.kind;d.seed=job.seed;d.factor=job.factor;d.operator_tag=job.tag;
          if(_use_gpu && cache_tables)d.table=moments.data();
        }
        auto consume=[&](int index,double mass){
          const auto& job=pending.at(std::size_t(index));
          if(fastcheb) {
            kpm::PhaseTimer fft(kpm::FastChebTransform);
            auto result=fast_transform->finish(mass,o.probes);fft.stop();
            save_optical_record(job.key,job.cache_record,result);
            kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
            kpm_optical_add(config.orders,job.factor,result.data(),sums[job.kind].data());
          }
          if(_use_gpu && cache_tables) {
            save_optical_record(job.key,job.cache_record,moments);
            kpm_optical_add(config.orders,job.factor,moments.data(),sums[job.kind].data());
          }
          if(guide_gpu)add_guide(job,guide_transform->finish(mass,o.probes));
          update_mass(job,mass/o.probes);
        };
        const auto callback=[](int index,double mass,void* state){
          (*static_cast<decltype(consume)*>(state))(index,mass);
        };
        std::array<char,512> error{};
        int cpu_pitch=0;
        bool cpu_projected=false,guide_projected=false;
        auto cpu_prepare=[&](int count,int rows,const void* left,const void* right){
          cpu_pitch=count*rows;
          if(cache_tables)return;
          if(cpu_grid)cpu_grid->prepare(cpu_pitch,static_cast<const Complex*>(left),static_cast<const Complex*>(right));
          else {
            kpm::PhaseTimer fft(kpm::FastChebTransform);(void)fft;
            cpu_projected=fast_transform->project_batch(cpu_pitch,
                static_cast<const Complex*>(left),static_cast<const Complex*>(right));
          }
          if(adaptive)guide_projected=guide_transform->project_batch(cpu_pitch,
              static_cast<const Complex*>(left),static_cast<const Complex*>(right));
        };
        const kpm::OpticalCpuPrepare cpu_prepare_callback=[](int count,int rows,const void* left,const void* right,void* state){
          (*static_cast<decltype(cpu_prepare)*>(state))(count,rows,left,right);
        };
        auto cpu_consume=[&](int index,double mass,const void* left,const void* right){
          if(cache_tables) {
            const auto& job=pending.at(std::size_t(index));
            moments.assign(config.orders,0);
            kpm::PhaseTimer numeric(kpm::OpticalCpu),contraction(kpm::OpticalCpuContract);
            if(kpm_optical_cpu_contract(2*dimension*o.probes,2*cpu_pitch,o.moments,
                1.0/o.probes,left,right,moments.data()))
              throw std::runtime_error("Cannot contract cached CPU optical record.");
            moments[0]=mass/o.probes;
            if(!std::all_of(moments.begin(),moments.end(),[](double v){return std::isfinite(v);}))
              throw std::runtime_error("Non-finite cached CPU optical record.");
            contraction.stop();numeric.stop();
            save_optical_record(job.key,job.cache_record,moments);
            kpm_optical_add(config.orders,job.factor,moments.data(),sums[job.kind].data());
          }else if(cpu_grid) {
            const auto& job=pending.at(std::size_t(index));
            cpu_grid->add(dimension*o.probes,cpu_pitch,index*dimension*o.probes,
                static_cast<const Complex*>(left),static_cast<const Complex*>(right),
                o.probes,mass,job.factor,sums[job.kind].data());
          }else if(fastcheb) {
            kpm::PhaseTimer fft(kpm::FastChebTransform);
            fast_transform->reset();fast_transform->add(dimension*o.probes,
                static_cast<const Complex*>(left),static_cast<const Complex*>(right),
                cpu_pitch,cpu_projected?cpu_pitch:0,index*dimension*o.probes);
            kpm_profile_count(kpm::FastChebRows,static_cast<long long>(dimension)*o.probes);
          }
          if(adaptive && (fastcheb || cpu_grid)) {
            const auto& job=pending.at(std::size_t(index));
            guide_transform->reset();guide_transform->add(dimension*o.probes,
                static_cast<const Complex*>(left),static_cast<const Complex*>(right),
                cpu_pitch,guide_projected?cpu_pitch:0,index*dimension*o.probes);
            add_guide(job,guide_transform->finish(mass,o.probes));
          }
          consume(index,mass);
        };
        const auto cpu_callback=[](int index,double mass,const void* left,const void* right,void* state){
          (*static_cast<decltype(cpu_consume)*>(state))(index,mass,left,right);
        };
        std::array<double*,3> targets{};
        for(int kind=0;kind<3;++kind)if(need[kind])targets[kind]=sums[kind].data();
        const int status=_use_gpu?
            kpm_optical_gpu_batch(dimension,o.moments,o.probes,batch_capacity,int(pending.size()),
                records.data(),o.workspace_mb,fastcheb?fast_transform->gpu_data(true,true):nullptr,
                callback,&consume,error.data(),int(error.size())):
            kpm_optical_cpu_batch(dimension,o.moments,o.probes,batch_capacity,int(pending.size()),
                records.data(),o.workspace_mb,cpu_mode,targets.data(),
                (fastcheb || cpu_grid || cache_tables)?cpu_prepare_callback:nullptr,&cpu_prepare,cpu_callback,&cpu_consume,
                error.data(),int(error.size()));
        if(status==6) {
          // No contraction/callback has run: replay every queued record exactly
          // once through the serial path after returning the batch allocation.
          batch_scope.release();batch_capacity=1;
          Messages::info(std::string("KPM optics: record batching unavailable; using serial records.")+
              (error[0]?std::string(" Reason: ")+error.data():std::string()));
          for(const auto& job:pending) {
            std::array<char,512> serial_error{};double mass=0;
            if(device_sums.active)kpm_optical_gpu_select(job.kind,job.factor);
            int result=0;
            if(cpu_grid) {
              moments.assign(1,cpu_grid->stream(job.h,job.p,*job.filter,job.seed,o.probes,job.factor,sums[job.kind].data()));
            }else if(fastcheb)result=fast_photon_record(*fast_transform,history,directory,job.h,job.p,o,*job.filter,
                job.seed,fast_batch,_use_gpu,history_budget,job.tag,moments,serial_error);
            else {
              moments.resize(config.orders);
              result=history.run(directory,"optics",dimension,o.moments,history_budget,[&](void* data){
                return kpm_optical_moments(dimension,job.h.rows.data(),job.h.columns.data(),job.h.values.data(),
                    job.p.rows.data(),job.p.columns.data(),job.p.values.data(),o.moments,o.probes,job.seed,tile,_use_gpu,
                    int(job.filter->initial.size()),job.filter->initial.data(),int(job.filter->final.size()),
                    job.filter->final.data(),data,moments.data(),serial_error.data(),int(serial_error.size()),
                    o.workspace_mb,job.tag,o.block_auto?1:0,0,job.factor,&mass);
              });
            }
            if(result)throw std::runtime_error(serial_error[0]?serial_error.data():"Optical serial fallback failed.");
            if(!cpu_grid && (fastcheb || !_use_gpu || !kpm_optical_gpu_consumed())) {
              kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
              kpm_optical_add(config.orders,job.factor,moments.data(),sums[job.kind].data());
            }
            if(!cpu_grid)save_optical_record(job.key,job.cache_record,moments);
            update_mass(job,moments[0]);serial_guide(job);
          }
        }else if(status)throw std::runtime_error(error[0]?error.data():"Optical record batch failed.");
        else if(adaptive && _use_gpu && !guide_gpu && fastcheb)
          for(const auto& job:pending)serial_guide(job);
        pending.clear();pending_bytes=0;
      };
      const auto configure_batches=[&](int maximum_row){
        if(mpi_queue || tbpm)return; // MPI tasks and TBPM batch internally; TBPM batches probes inside its O(N*R) time-propagation core.
        if(!_use_gpu || (dimension<=64 && (fastcheb || cache_tables || device_sums.active))) {
          batch_capacity=_use_gpu?
              kpm_optical_gpu_batch_capacity(dimension,o.moments,o.probes,o.workspace_mb,fastcheb?1:0,maximum_row):
              kpm_optical_cpu_batch_capacity(dimension,o.moments,o.probes,o.workspace_mb,
                  cpu_mode,
                  int(std::count(need.begin(),need.end(),true)));
          if(cpu_grid)batch_capacity=std::min(batch_capacity,cpu_grid->rows_limit()/dimension/o.probes);
          batch_capacity=std::max(1,batch_capacity);
          // Do not reserve a full batch for a smaller requested mesh.
          const auto requested=std::min<std::size_t>(batch_capacity,adaptive?1:points.size())*channels*
              std::count(need.begin(),need.end(),true);
          batch_capacity=int(std::min<std::size_t>(batch_capacity,requested));
          batch_scope.active=batch_capacity>1;
          if(batch_scope.active)pending.reserve(batch_capacity);
          if(batch_scope.active)Messages::info(std::string("KPM optics: ")+(_use_gpu?"CUDA":"CPU")+
              " record batch capacity = "+std::to_string(batch_capacity)+
              (_use_gpu?"; recurrences share one launch.":"; record/probe tasks share one CPU team."));
        }
      };
      bool batches_configured=false,first_evaluation=true;
      on_root([&]{if(!_use_gpu){configure_batches(0);batches_configured=true;}});
      const auto compute_nodes=[&](const std::vector<KPoint>& nodes){
      std::vector<kpm::AdaptiveK::Values> responses;
      if(adaptive)responses.reserve(nodes.size());
      for(std::size_t k=0;k<nodes.size();++k) {
        if(adaptive)on_root([&]{
          for(auto& values:sums)std::fill(values.begin(),values.end(),0);
          for(auto& values:guide_sums)std::fill(values.begin(),values.end(),0);
        });
        OpticalMatrix h;kpm::Fingerprint h_hash;double c=0,a=0;
        if(first_evaluation && !refresh_first) {
          h=std::move(preflight);h_hash=unused_hash;c=center;a=half;
        }else read_h(nodes[k].cartesian,h,h_hash,c,a);
        first_evaluation=false;
        on_root([&]{
          if(h.n!=dimension)throw std::runtime_error("Hamiltonian dimension changed across the optical k-grid.");
          if(!batches_configured && _use_gpu && dimension<=64) {
            int maximum_row=0;
            for(int row=0;row<dimension;++row)maximum_row=std::max(maximum_row,h.rows[row+1]-h.rows[row]);
            configure_batches(maximum_row);batches_configured=true;
          }
          minimum_resolution=std::min(minimum_resolution,pi*a/o.moments);
          maximum_resolution=std::max(maximum_resolution,pi*a/o.moments);
          std::ostringstream line;line<<(adaptive?"KPM IAI sample (":"KPM optics k-point (")<<nodes[k].scaled(0)<<", "<<nodes[k].scaled(1)<<", "
            <<nodes[k].scaled(2)<<") ("<<k+1<<'/'<<nodes.size()<<")";kpm::progress(line.str());
        });
        for(int channel=0;channel<channels;++channel) {
          OpticalMatrix p;
          read_operator(nodes[k].cartesian,channel,root?h.n:0,p);
          on_root([&]{
            auto hash=h_hash;hash_matrix(hash,p);
            kpm::MomentFileRecord record;record.hamiltonian=hash.value();record.center=c;record.half_width=a;
            record.dimension=dimension;
            for(int axis=0;axis<3;++axis)record.folded_k[axis]=nodes[k].cartesian(axis);
            for(int kind=0;kind<3;++kind) {
              if(!need[kind])continue;
              const auto key=kind==bare_index?optical_key(nodes[k].cartesian,channel):
                  population_key(nodes[k].cartesian,channel,o,kind);
              const double factor=adaptive?1.0/channels:nodes[k].weight/(weight_sum*channels);
              if(device_sums.active)kpm_optical_gpu_select(kind,factor);
              bool found=false,record_reduced=false;
              for(auto& source:sources) {
                if(!source.reader)continue;
                const auto* old=source.reader->find(key);
                if(!old)continue;
                try {
                  if(old->dimension!=dimension || old->hamiltonian!=record.hamiltonian || old->center!=c || old->half_width!=a)
                    throw std::runtime_error("H(k), optical operator, dimension or scaling changed at a requested k-point");
                  kpm::timed_cache([&] { source.reader->read(key,moments); });found=true;break;
                }catch(const std::exception& e) {
                  Messages::info("WARNING: KPM optics cache rejected: "+source.path+"; reason: "+cache_reason(e));
                  source.reader.reset();
                  if(source.previous){saving=false;writer.reset();}
                }
              }
              if(found)++reused;
              else {
                auto& filter=filters[kind];
                if(!filter) {
                  filter=std::make_unique<kpm::OccupationFilters>(kpm::optical_filters(o,c,a,Weight(kind)));
                  kpm::progress(std::string("KPM ")+weight_name(kind)+" filter orders: initial = "+
                      std::to_string(filter->initial.size())+", final = "+std::to_string(filter->final.size()));
                }
                const auto seed=probe_seed(nodes[k].cartesian,channel);
                auto device_key=h_hash;device_key.add(c);device_key.add(a);
                const auto tag=static_cast<std::int64_t>(device_key.value());
                const bool zero=(filter->initial.size()==1 && filter->initial.front()==0) ||
                    (filter->final.size()==1 && filter->final.front()==0);
                if(mpi_queue && !zero) {
                  double norm_squared=0;for(const auto& value:p.values)norm_squared+=std::norm(value);
                  auto task=optical_mpi_packet(h,p,o,*filter,seed,tag,c,a,_use_gpu,adaptive && fastcheb);
                  mpi_queue->submit(std::move(task),[&,key,record,kind,factor,norm_squared](kpm::MpiPacket&& result) {
                    const auto main=std::size_t(config.orders);
                    if(result.reals.size()!=main+(adaptive && fastcheb?18:0))
                      throw std::runtime_error("Invalid MPI optical result size");
                    if(adaptive && fastcheb)
                      kpm_optical_add(18,factor,result.reals.data()+main,guide_sums[kind].data());
                    result.reals.resize(main);
                    save_optical_record(key,record,result.reals);
                    kpm_optical_add(config.orders,factor,result.reals.data(),sums[kind].data());
                    if(kind==reverse_index && _plot_spontaneous_emission && norm_squared>0) {
                      has_emission_operator=true;
                      relative_emission_mass=std::max(relative_emission_mass,std::abs(result.reals[0])/norm_squared);
                    }
                  });
                  ++computed;continue;
                }

                const auto matrix_bytes=[](const OpticalMatrix& matrix){
                  return (matrix.rows.size()+matrix.columns.size())*sizeof(int)+matrix.values.size()*sizeof(Complex);
                };
                const auto queued_bytes=matrix_bytes(h)+matrix_bytes(p);
                if(batch_capacity>1 && !zero && double(queued_bytes)<=queue_budget &&
                    (!_use_gpu || (filter->initial.size()<=kpm::optical_batch_max_filter &&
                    filter->final.size()<=kpm::optical_batch_max_filter))) {
                  if(double(pending_bytes)+queued_bytes>queue_budget)flush_records();
                  // A memory-triggered flush may have disabled batching.
                  if(batch_capacity>1) {
                    pending.push_back({h,p,filter.get(),seed,tag,kind,factor,key,record});pending_bytes+=queued_bytes;
                    ++computed;
                    if(pending.size()>=std::size_t(batch_capacity))flush_records();
                    kpm::progress("KPM optics: record queued/computed in optical batch.");
                    continue;
                  }
                }
                // Local batches preserve their accumulation boundary. An analytic
                // zero in the MPI path need not stall unrelated numeric records.
                if(!mpi_queue)flush_records();
                if(device_sums.active)kpm_optical_gpu_select(kind,factor);
                moments.resize((cpu_sum || cpu_grid)?1:config.orders);
                if((filter->initial.size()==1 && filter->initial.front()==0) ||
                   (filter->final.size()==1 && filter->final.front()==0)) {
                  std::fill(moments.begin(),moments.end(),0);
                  record_reduced=true; // Zero contributes nothing, including on the host path.
                }else {
                  // Forward and reverse estimates share the same random probes.
                  std::array<char,512> error{};
                  kpm::PhaseTimer optical_time(kpm::OpticalWall);
                  double trace_mass=0;
                  const auto two_energy_record=[&](bool reduce) {
                    return history.run(directory,"optics",dimension,o.moments,history_budget,[&](void* data){
                      return kpm_optical_moments(dimension,h.rows.data(),h.columns.data(),h.values.data(),
                        p.rows.data(),p.columns.data(),p.values.data(),o.moments,o.probes,seed,tile,_use_gpu,
                        static_cast<int>(filter->initial.size()),filter->initial.data(),
                        static_cast<int>(filter->final.size()),filter->final.data(),
                        data,reduce?sums[kind].data():moments.data(),error.data(),error.size(),o.workspace_mb,
                        static_cast<std::int64_t>(device_key.value()),o.block_auto?1:0,reduce?1:0,factor,&trace_mass);
                    });
                  };
                  int status=0;
                  if(cpu_grid) {
                    // A serial tile uses the history fraction of workspace.
                    // Release an earlier completed batch before allocating it.
                    kpm_optical_cpu_batch_release();
                    moments[0]=cpu_grid->stream(h,p,*filter,seed,o.probes,factor,sums[kind].data());
                    record_reduced=true;
                  }else if(tbpm) {
                    kpm::OpticalBatchRecord job;
                    job.hr=h.rows.data();job.hc=h.columns.data();job.hv=h.values.data();
                    job.pr=p.rows.data();job.pc=p.columns.data();job.pv=p.values.data();
                    job.initial=filter->initial.data();job.final=filter->final.data();
                    job.ni=int(filter->initial.size());job.nf=int(filter->final.size());
                    job.seed=seed;job.kind=kind;job.operator_tag=tag;
                    status=tbpm_transform->record(dimension,job,o,_use_gpu,moments.data(),error.data(),int(error.size()));
                  }else status=fastcheb?fast_photon_record(*fast_transform,history,directory,h,p,o,*filter,
                      seed,fast_batch,_use_gpu,history_budget,static_cast<std::int64_t>(device_key.value()),moments,error):
                      two_energy_record(cpu_sum);
                  if(cpu_sum && status==6) {
                    cpu_sum=false;moments.resize(config.orders);
                    Messages::info("KPM optics: CPU direct accumulation unavailable; using per-record tables.");
                    status=two_energy_record(false);
                  }else if(cpu_sum && status==0) {
                    moments[0]=trace_mass;record_reduced=true;
                    kpm_profile_count(kpm::OpticalCpuReducedRecords,1);
                  }
                  if(status)throw std::runtime_error(error[0]?error.data():
                      (status==2?"Cannot allocate KPM optical recurrence workspace.":"Non-finite or invalid KPM optical moments."));
                }
                ++computed;
              }
              if(adaptive) {
                auto& filter=filters[kind];
                if(!filter)filter=std::make_unique<kpm::OccupationFilters>(kpm::optical_filters(o,c,a,Weight(kind)));
                auto tag=h_hash;tag.add(c);tag.add(a);
                if(guide_gpu) {
                  const bool empty=(filter->initial.size()==1 && filter->initial[0]==0) ||
                      (filter->final.size()==1 && filter->final[0]==0);
                  if(!empty) {
                    const auto values=guide_transform->finish(moments[0]*o.probes,o.probes);
                    kpm_optical_add(18,factor,values.data(),guide_sums[kind].data());
                  }
                }else serial_guide_values(h,p,*filter,probe_seed(nodes[k].cartesian,channel),
                    static_cast<std::int64_t>(tag.value()),kind,factor);
              }
              if(kind==reverse_index && _plot_spontaneous_emission) {
                double norm_squared=0;
                for(const auto& value:p.values)norm_squared+=std::norm(value);
                if(norm_squared>0) {
                  has_emission_operator=true;
                  relative_emission_mass=std::max(relative_emission_mass,std::abs(moments[0])/norm_squared);
                }
              }
              save_optical_record(key,record,moments);
              auto& target=sums[kind];
              if(!record_reduced && (!device_sums.active || !kpm_optical_gpu_consumed())) {
                kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
                kpm_optical_add(config.orders,factor,moments.data(),target.data());
              }
              kpm::progress(std::string("KPM optics channel ")+(o.isotropic?std::string(1,"xyz"[channel]):"selected")+
                  " ("+weight_name(kind)+")"+(found?": cache hit.":(photon_solver?": photon contraction computed.":": moments computed.")));
            }
          });
        }
        on_root([&]{
          if(!adaptive && k+1<nodes.size())return;
          flush_records();
          if(!adaptive)batch_scope.release();
          if(device_sums.active) {
            kpm::PhaseTimer optical_time(kpm::OpticalWall);
            for(int kind=0;kind<3;++kind)if(need[kind]) {
              moments.resize(config.orders);
              if(kpm_optical_gpu_download(kind,moments.data()))
                throw std::runtime_error("Cannot download finite CUDA optical totals.");
              // A resource fallback may have added some records on the host.
              kpm_optical_add(config.orders,1,moments.data(),sums[kind].data());
            }
            kpm_optical_gpu_end();device_sums.active=false;
          }
          if(adaptive && !fastcheb && !cpu_grid) {
            // The aggregate table already contains the same filtered probes
            // and polarization weights. Reconstruct only its low-order block;
            // this guide needs neither another recurrence nor another M*M GEMM.
            const int m=guide_options.moments;
            std::vector<double> block(std::size_t(m)*m);
            std::vector<double> density(std::size_t(guide_options.initial_bins)*guide_options.final_bins);
            const double area=(o.valence[1]-o.valence[0])/guide_options.initial_bins*
                ((o.conduction[1]-o.conduction[0])/guide_options.final_bins);
            for(int kind=0;kind<3;++kind)if(need[kind]) {
              for(int j=0;j<m;++j)std::copy_n(sums[kind].data()+std::size_t(j)*o.moments,m,
                  block.data()+std::size_t(j)*m);
              if(kpm_optical_reconstruct(m,guide_options.initial_bins,guide_options.final_bins,
                  block.data(),guide_ai.data(),guide_af.data(),density.data()))
                throw std::runtime_error("IAI low-order moment guide reconstruction failed.");
              for(auto& value:density)value/=area;
              const std::vector<double> empty;
              for(int i=0;i<17;++i) {
                const double photon=o.photon[0]+double(i)/16*(o.photon[1]-o.photon[0]);
                guide_sums[kind][i+1]=photon_integrals(density,empty,guide_options,photon).first;
              }
            }
          }
          if(!_use_gpu && !photon_solver) {
            kpm::PhaseTimer cpu(kpm::OpticalCpu),optical_time(kpm::OpticalWall),validation(kpm::OpticalCpuValidation);
            (void)cpu;(void)optical_time;(void)validation;
            for(int kind=0;kind<3;++kind)if(need[kind] &&
                kpm_optical_cpu_validate(sums[kind].size(),sums[kind].data()))
              throw std::runtime_error("Non-finite CPU optical accumulated integrals.");
          }
          kpm::PhaseTimer reconstruction(kpm::Reconstruction);
          if(photon_solver) {
            if(reconstruct_net && need[reverse_index])
              kpm_optical_add(config.orders,-1,sums[reverse_index].data(),sums[forward_index].data());
            for(int kind=0;kind<3;++kind)if(!densities[kind].empty())
              for(std::size_t j=0;j<sums[kind].size();++j)densities[kind][j]=sums[kind][j]/volume;
            return;
          }
          const double di=(o.valence[1]-o.valence[0])/o.initial_bins,df=(o.conduction[1]-o.conduction[0])/o.final_bins;
          const double normalization=1/(volume*di*df);
          if(reconstruct_net && need[reverse_index])
            kpm_optical_add(cpu_grid?cpu_grid->size():config.orders,-1,sums[reverse_index].data(),sums[forward_index].data());
          if(cpu_grid) {
            for(int kind=0;kind<3;++kind)if(!densities[kind].empty())
              for(std::size_t j=0;j<sums[kind].size();++j)densities[kind][j]=sums[kind][j]*normalization;
            return;
          }
          {
            const auto ai=integrated_basis(o.moments,o.initial_bins,o.valence,c,a);
            const auto af=integrated_basis(o.moments,o.final_bins,o.conduction,c,a);
            for(int kind=0;kind<3;++kind)if(!densities[kind].empty()) {
              auto& target=densities[kind];
              if(kpm_optical_reconstruct(o.moments,o.initial_bins,o.final_bins,sums[kind].data(),ai.data(),af.data(),target.data()))
                throw std::runtime_error("KPM optical reconstruction failed (allocation or non-finite result).");
              for(auto& value:target)value*=normalization;
            }
          }
        });
        if(adaptive) {
          std::vector<double> response;
          on_root([&]{
            response.assign(3*std::size_t(o.photon_points)+51,0);
            const std::vector<double> empty;
            const int net_kind=filled?bare_index:forward_index;
            for(int i=0;i<o.photon_points;++i) {
              if(fastcheb) {
                for(int kind=0;kind<3;++kind)if(!densities[kind].empty())
                  response[std::size_t(kind)*o.photon_points+i]=densities[kind][std::size_t(i)+1];
              }else {
                const double photon=o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
                const auto integral=photon_integrals(need_net?densities[net_kind]:empty,
                    _plot_spontaneous_emission?densities[reverse_index]:empty,o,photon);
                if(need_net)response[std::size_t(net_kind)*o.photon_points+i]=integral.first;
                if(_plot_spontaneous_emission)response[std::size_t(reverse_index)*o.photon_points+i]=integral.second;
              }
            }
            for(int kind=0;kind<3;++kind) {
              if(!guide_sums[kind].empty()) {
                // A signed net response is monitored separately from emission.
                for(int i=0;i<17;++i) {
                  double value=guide_sums[kind][i+1];
                  if(kind==forward_index && reconstruct_net && need[reverse_index])
                    value-=guide_sums[reverse_index][i+1];
                  response[3*std::size_t(o.photon_points)+17*kind+i]=value/volume;
                }
              }
            }
          });
          comm.broadcast(response);responses.push_back(std::move(response));
        }
      }
      return responses;
      };
      if(!adaptive)compute_nodes(points);
      else {
        const auto width=3*std::size_t(o.photon_points)+51;
        std::uint64_t cache_entries=660;
        on_root([&]{
          const double bytes=std::min(128.0*1048576,0.02*o.workspace_mb*1048576);
          const double per_entry=sizeof(double)*double(width)+256;
          // Active spectra, marginal estimates, temporary replacement panels
          // and the LRU share this budget. Do not cap memory by evaluation count.
          if(660*per_entry>bytes)
            throw std::runtime_error("optics.workspace_mb is too small for the initial 343-point IAI tree and its marginals; reduce the photon grid or increase workspace.");
          cache_entries=std::uint64_t(std::floor(bytes/per_entry));
        });
        comm.broadcast(cache_entries);
        std::vector<kpm::AdaptiveK::Group> groups;
        for(int kind=0;kind<3;++kind) {
          groups.push_back({std::size_t(kind)*o.photon_points,std::size_t(o.photon_points),o.k_tolerance});
          groups.push_back({3*std::size_t(o.photon_points)+17*kind,17,std::max(0.05,o.k_tolerance)});
        }
        const auto evaluate=[&](const std::vector<kpm::AdaptiveK::Point>& fractions){
          std::vector<KPoint> nodes;nodes.reserve(fractions.size());
          for(const auto& fraction:fractions)nodes.push_back(make_adaptive_point(fraction));
          return compute_nodes(nodes);
        };
        const auto observe=[&](const kpm::AdaptiveK::Snapshot& state) {
          int stop=0;
          on_root([&]{
            const auto& edge=*edge_refinement;
            const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            const auto evaluated=adaptive_evaluations+state.evaluations;
            ++live_frame;
            const auto write=[&](const std::string& name,const auto& body) {
              const auto path=directory+"/"+name,tmp=path+".tmp";
              std::ofstream out(tmp);
              if(!out)throw std::runtime_error("Cannot write "+tmp);
              out.exceptions(std::ios::badbit|std::ios::failbit);out<<std::setprecision(16);
              out<<"# Live IAI spectrum; complete committed rule; same normalization as final output.\n"
                  <<"# frame: "<<live_frame<<"\n# spectral_bound_restart: "<<adaptive_restarts
                  <<"\n# committed_refinements: "<<state.refinements
                  <<"\n# evaluated_k_points: "<<evaluated<<"\n# active_k_points: "<<state.active_k_points
                  <<"\n# elapsed_s: "<<elapsed<<"\n# refinement_target: "<<o.k_refinement_target
                  <<"\n# stage: "<<edge.stage<<"\n# optical_onset_status: "<<edge.status
                  <<"\n# estimated_optical_onset_eV: "<<edge.onset
                  <<"\n# onset_resolution_eV: "<<edge.resolution
                  <<"\n# edge_upper_eV: "<<edge.edge_upper<<"\n# frontier_eV: "<<edge.frontier
                  <<"\n# onset_shift_from_anchor_eV: "<<edge.onset_shift
                  <<"\n# near_edge_spectrum_change: "<<edge.spectrum_change
                  <<"\n# near_edge_primary_relative_error: "<<edge.edge_error
                  <<"\n# near_edge_auxiliary_relative_error: "<<edge.edge_aux_error
                  <<"\n# target_error_ratio: "<<edge.target_error_ratio
                  <<"\n# stable_edge_confirmations: "<<edge.confirmations
                  <<"\n# band_edge_stable: "<<(edge.edge_stable?"true":"false")
                  <<"\n# finished: "<<(state.finished?"true":"false")
                  <<"\n# converged: "<<(state.converged?"true":"false")
                  <<"\n# reason: "<<state.reason<<"\n# method: "<<o.method
                  <<"\n# relative_tolerance: "<<o.k_tolerance
                  <<"\n# num_moments: "<<o.moments<<"\n# num_random_vectors: "<<o.probes
                  <<"\n# num_energy_bins: "<<o.initial_bins<<' '<<o.final_bins
                  <<"\n# valence_window_eV: "<<o.valence[0]<<' '<<o.valence[1]
                  <<"\n# conduction_window_eV: "<<o.conduction[0]<<' '<<o.conduction[1]
                  <<"\n# cell_volume_m3: "<<volume<<"\n# refractive_index: "<<o.refractive_index
                  <<"\n# occupation: "<<(o.ground_state?"filled_VB_empty_CB":(o.auto_fermi?"equilibrium_auto":"specified_fermi"))
                  <<"\n# temperature_K: "<<o.temperature<<"\n# mu_valence_eV: "<<o.mu_v
                  <<"\n# mu_conduction_eV: "<<o.mu_c
                  <<"\n# polarization: "<<(o.isotropic?"isotropic":"selected_real")<<'\n';
              body(out);out.close();
              // POSIX rename replaces an old snapshot atomically. Do not remove
              // the old file first: readers must never see a partially written rule.
              std::filesystem::rename(tmp,path);
            };
            const auto sample=[&](int i) {
              const double photon=o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
              const int net_kind=filled?bare_index:forward_index;
              return optical_photon(photon,need_net?state.value[std::size_t(net_kind)*o.photon_points+i]:0,
                  _plot_spontaneous_emission?state.value[2*std::size_t(o.photon_points)+i]:0,o);
            };
            if(_plot_optical_absorption)write("kpm_optical_absorption_live.dat",[&](std::ostream& out){
              out<<"# Net absorption; negative alpha indicates gain; finite-probe values are preserved.\n"
                  <<"# columns: E_photon_eV sigma1_S_per_m epsilon2 alpha_cm_inverse\n";
              for(int i=0;i<o.photon_points;++i) {
                const double photon=o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
                const auto p=sample(i);out<<photon<<' '<<p.sigma<<' '<<p.epsilon2<<' '<<p.alpha<<'\n';
              }
            });
            if(_plot_optical_gain)write("kpm_optical_gain_live.dat",[&](std::ostream& out){
              out<<"# columns: E_photon_eV gain_cm_inverse\n";
              for(int i=0;i<o.photon_points;++i) {
                const double photon=o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
                out<<photon<<' '<<-sample(i).alpha<<'\n';
              }
            });
            if(_plot_spontaneous_emission)write("kpm_spontaneous_emission_live.dat",[&](std::ostream& out){
              out<<(o.isotropic?"# Total spontaneous emission, integrated over directions and polarizations.\n# columns: E_photon_eV photons_per_s_cm3_eV power_W_per_cm3_eV\n":
                  "# Differential spontaneous emission per selected polarization and solid angle.\n# columns: E_photon_eV photons_per_s_cm3_eV_sr power_W_per_cm3_eV_sr\n");
              for(int i=0;i<o.photon_points;++i) {
                const double photon=o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
                const auto p=sample(i);out<<photon<<' '<<p.rate<<' '<<p.power<<'\n';
              }
            });
            std::ofstream progress(directory+"/kpm_optics_iai_progress.dat",std::ios::app);
            if(!progress)throw std::runtime_error("Cannot append kpm_optics_iai_progress.dat.");
            progress.exceptions(std::ios::badbit|std::ios::failbit);
            progress<<std::setprecision(16)<<live_frame<<' '<<adaptive_restarts<<' '<<state.refinements
                <<' '<<evaluated<<' '<<state.active_k_points<<' '<<elapsed<<' '<<edge.onset<<' '<<edge.resolution
                <<' '<<edge.onset_shift<<' '<<edge.spectrum_change<<' '<<edge.edge_error
                <<' '<<edge.edge_aux_error<<' '<<edge.target_error_ratio<<' '<<edge.edge_stable
                <<' '<<edge.frontier<<' '<<state.finished<<' '<<state.converged<<' '<<edge.stage<<'\n';
            progress.close();
            std::ostringstream line;line<<"KPM IAI refinement "<<state.refinements<<" (restart "<<adaptive_restarts
                <<"): evaluated/active k = "<<evaluated<<'/'<<state.active_k_points
                <<"; stage = "<<edge.stage<<"; estimated optical onset = "<<edge.onset
                <<" eV ("<<edge.status<<"); resolution = "<<edge.resolution
                <<" eV; onset shift = "<<edge.onset_shift<<"; near-edge change/error = "
                <<edge.spectrum_change<<'/'<<edge.edge_error<<"; edge auxiliary error = "<<edge.edge_aux_error
                <<"; target error/tolerance = "<<edge.target_error_ratio<<"; edge stable = "<<edge.edge_stable
                <<"; frontier = "<<edge.frontier<<" eV; elapsed = "<<elapsed<<" s";
            if(state.finished)line<<"; "<<(state.converged?"converged":state.reason);
            Messages::info(line.str());
            if(!state.finished)stop=std::filesystem::exists(directory+"/kpm_optics_iai.stop")?1:0;
          });
          comm.broadcast(stop);
          return stop==0;
        };
        for(;;) {
          // The controller runs on all provider ranks. Broadcast the root's
          // scale-derived resolution before making any scheduling decisions.
          double resolution=0;
          on_root([&]{resolution=std::max({2*pi*half/o.moments,
              (o.valence[1]-o.valence[0])/o.initial_bins,
              (o.conduction[1]-o.conduction[0])/o.final_bins});});
          comm.broadcast(resolution);
          edge_refinement=std::make_unique<OpticalEdgeRefinement>(o,filled?bare_index:forward_index,resolution);
          const auto control=[&](const kpm::AdaptiveK::Snapshot& state,std::vector<kpm::AdaptiveK::Group>& plan) {
            return edge_refinement->update(state,plan);
          };
          const auto remaining=std::size_t(o.k_max_points)-adaptive_evaluations;
          if(remaining<343)throw SolveFailedException("IAI work limit exhausted while expanding spectral bounds; increase max_k_points.");
          kpm::AdaptiveK integration(width,groups,remaining,o.k_max_depth,std::size_t(cache_entries),evaluate,control,observe);
          try {
            adaptive_result=integration.run();
            adaptive_evaluations+=adaptive_result.evaluations;
            adaptive_hits+=adaptive_result.cache_hits;
            break;
          }catch(const kpm::AdaptiveK::BoundsChanged&) {
            adaptive_evaluations+=integration.evaluations();
            if(++adaptive_restarts>8)throw SolveFailedException("IAI spectral bounds did not stabilize after eight expansions.");
            on_root([&]{
              batch_scope.release();pending.clear();pending_bytes=0;
              writer.reset();lock.reset();sources.clear();stored.clear();
              history=OpticalHistory();guide_history=OpticalHistory();
              fast_transform.reset();guide_transform.reset();cpu_grid.reset();
              for(auto& filter:filters)filter.reset();
              common_center=center=0.5*required_lower+0.5*required_upper;
              common_half=half=0.575*(required_upper-required_lower);
              if(!std::isfinite(center) || !std::isfinite(half) || half<=0)
                throw std::runtime_error("Invalid expanded IAI spectral bounds.");
              expand_bounds=0;refresh_first=true;first_evaluation=true;
              saving=o.save_cache!="none";minimum_resolution=std::numeric_limits<double>::infinity();
              maximum_resolution=relative_emission_mass=0;has_emission_operator=false;
              Messages::info("KPM IAI: expanded spectral bounds with 15% headroom; restarting scale-dependent spectra with remaining work budget.");
            });
            comm.broadcast(expand_bounds);comm.broadcast(center);comm.broadcast(half);
            if(o.auto_fermi && o.temperature>0)solve_equilibrium_fermi(points,volume,weight_sum,center,half);
            prepare_scale();prepare_cache();prepare_sums();
            on_root([&]{
              batch_capacity=1;batches_configured=false;
              if(!_use_gpu){configure_batches(0);batches_configured=true;}
            });
          }
        }
        on_root([&]{
          batch_scope.release();
          for(int kind=0;kind<3;++kind)if(!densities[kind].empty()) {
            densities[kind].assign(std::size_t(o.photon_points)+1,0);
            for(int i=0;i<o.photon_points;++i)
              densities[kind][std::size_t(i)+1]=adaptive_result.value[std::size_t(kind)*o.photon_points+i];
          }
          std::ostringstream line;line<<"KPM IAI: "<<(adaptive_result.converged?"quadrature converged":"QUADRATURE NOT CONVERGED")
              <<"; evaluated k-points = "<<adaptive_evaluations
              <<"; active quadrature k-points = "<<adaptive_result.active_k_points
              <<"; committed refinements = "<<adaptive_result.refinements
              <<" (kx/ky/kz = "<<adaptive_result.axis_refinements[0]<<'/'
              <<adaptive_result.axis_refinements[1]<<'/'<<adaptive_result.axis_refinements[2]<<')'
              <<"; reused samples = "<<adaptive_hits
              <<"; spectral-bound restarts = "<<adaptive_restarts<<"; relative tolerance = "<<o.k_tolerance;
          if(!adaptive_result.converged)line<<"; reason = "<<adaptive_result.reason;
          Messages::info(line.str());
          std::ostringstream errors;
          errors<<"KPM IAI maximum relative errors (bare/net/reverse): primary = ";
          for(int kind=0;kind<3;++kind)errors<<(kind?"/":"")<<adaptive_result.group_relative_errors[2*kind];
          errors<<"; auxiliary = ";
          for(int kind=0;kind<3;++kind)errors<<(kind?"/":"")<<adaptive_result.group_relative_errors[2*kind+1];
          Messages::info(errors.str());
          if(!adaptive_result.converged)Messages::info("WARNING: IAI outputs retain the current complete rule, with convergence=false; reason: "+adaptive_result.reason+". Inspect edge stability and the full-range errors separately.");

        });
      }
      restore_h();
    }catch(...) {
      const auto failure=std::current_exception();
      // P assembly overwrites UPTIGHT's current H buffer. Restore it collectively
      // even on failures, so another simulation does not accidentally receive P.
      try{restore_h();}catch(...){}
      std::rethrow_exception(failure);
    }
  }
  history=OpticalHistory();guide_history=OpticalHistory();guide_transform.reset();
  const bool cpu_grid_used=bool(cpu_grid);cpu_grid.reset();
  std::vector<double>().swap(moments);
  on_root([&]{
    if(adaptive) {
      if(adaptive_result.error.empty()) {
        adaptive_result.error.assign(3*std::size_t(o.photon_points),0);
        adaptive_result.group_relative_errors.assign(6,0);
        Messages::info("KPM IAI: analytically empty occupations; no k quadrature required.");
      }
      std::ofstream out(directory+"/kpm_optics_k_quadrature.dat");
      if(!out)throw std::runtime_error("Cannot write kpm_optics_k_quadrature.dat.");
      out.exceptions(std::ios::badbit|std::ios::failbit);
      out<<std::setprecision(16)<<"# IAI k quadrature of finite-M, fixed-probe spectra; errors exclude stochastic and Jackson errors.\n"
          <<"# converged: "<<(adaptive_result.converged?"true":"false")
          <<"\n# scheduler: persistent_nested_tree"
          <<"\n# evaluated_k_points: "<<adaptive_evaluations<<"\n# cache_hits: "<<adaptive_hits
          <<"\n# active_quadrature_k_points: "<<adaptive_result.active_k_points
          <<"\n# committed_refinements: "<<adaptive_result.refinements
          <<"\n# interval_refinements_kx_ky_kz: "<<adaptive_result.axis_refinements[0]<<' '
          <<adaptive_result.axis_refinements[1]<<' '<<adaptive_result.axis_refinements[2];
      if(edge_refinement) {
        const auto& edge=*edge_refinement;
        out<<"\n# refinement_target: "<<o.k_refinement_target<<"\n# refinement_stage: "<<edge.stage
            <<"\n# optical_onset_status: "<<edge.status<<"\n# estimated_optical_onset_eV: "<<edge.onset
            <<"\n# onset_resolution_eV: "<<edge.resolution
            <<"\n# band_edge_stable: "<<(edge.edge_stable?"true":"false")
            <<"\n# near_edge_primary_relative_error: "<<edge.edge_error
            <<"\n# near_edge_auxiliary_relative_error: "<<edge.edge_aux_error
            <<"\n# target_error_ratio: "<<edge.target_error_ratio
            <<"\n# refinement_frontier_eV: "<<edge.frontier;
      }
      out<<"\n# primary_relative_errors_bare_net_reverse:";
      for(int kind=0;kind<3;++kind)out<<' '<<adaptive_result.group_relative_errors[2*kind];
      out<<"\n# auxiliary_relative_errors_bare_net_reverse:";
      for(int kind=0;kind<3;++kind)out<<' '<<adaptive_result.group_relative_errors[2*kind+1];
      out<<"\n# columns: E_photon_eV bare_error net_error emission_error [velocity_density_per_eV]\n";
      for(int i=0;i<o.photon_points;++i) {
        out<<o.photon[0]+double(i)/(o.photon_points-1)*(o.photon[1]-o.photon[0]);
        for(int kind=0;kind<3;++kind)out<<' '<<adaptive_result.error[std::size_t(kind)*o.photon_points+i];
        out<<'\n';
      }
      out.close();
    }
    const double di=(o.valence[1]-o.valence[0])/o.initial_bins,df=(o.conduction[1]-o.conduction[0])/o.final_bins;
    const auto diagnose=[&](const std::vector<double>& data,const std::string& label,bool signed_density=false){
      std::size_t negative=0;double minimum=0,maximum=0,negative_mass=0,absolute_mass=0;
      const auto begin=data.begin()+((photon_output && !data.empty())?1:0);
      for(auto it=begin;it!=data.end();++it) {
        const double value=*it;
        if(!std::isfinite(value))throw std::runtime_error("Non-finite "+label+" transition density.");
        maximum=std::max(maximum,std::abs(value));
        if(value<0){++negative;minimum=std::min(minimum,value);}
      }
      if(maximum>0)for(auto it=begin;it!=data.end();++it) {
        const double value=*it;
        absolute_mass+=std::abs(value)/maximum;
        if(value<0)negative_mass-=value/maximum;
      }
      if(negative && !signed_density) {
        std::ostringstream warning;warning<<"WARNING: KPM "<<label<<" finite-probe/filter noise: negative bins = "<<negative
            <<", minimum density = "<<minimum<<", negative absolute-weight fraction = "
            <<negative_mass/std::max(absolute_mass,std::numeric_limits<double>::min())<<". Values are preserved.";
        Messages::info(warning.str());
      }
      return negative;
    };
    const auto& density=densities[bare_index];
    const auto& emission_density=densities[reverse_index];
    const auto negative=diagnose(density,"optics"),negative_emission=diagnose(emission_density,"reverse");
    auto& absorption_density=densities[forward_index];
    const auto negative_forward=diagnose(absorption_density,reconstruct_net?"net":"forward",reconstruct_net);
    // f_v(1-f_c) - (1-f_v)f_c = f_v - f_c. This is a signed density:
    // population inversion is physical gain, not negative probe noise.
    if(!reconstruct_net && need[forward_index] && need[reverse_index])for(std::size_t i=0;i<absorption_density.size();++i)
      absorption_density[i]-=emission_density[i];
    const std::vector<double> empty;
    const auto& net=need_net?(filled?density:absorption_density):empty;
    // Conservative heuristic for unresolved thermal weights, including long
    // Clenshaw recurrences. This flag is not an a posteriori error bound.
    const bool weak_emission=_plot_spontaneous_emission && !o.ground_state && o.temperature>0 && has_emission_operator &&
        relative_emission_mass<std::pow(64*kpm::occupation_filter_max_orders*std::numeric_limits<double>::epsilon(),4);
    if(weak_emission)Messages::info("WARNING: KPM emission carrier weight is at or below polynomial-filter precision; the thermal spectrum and its peak may be numerically unresolved.");
    if(!std::isfinite(minimum_resolution))minimum_resolution=maximum_resolution=0;
    std::ostringstream summary;
    summary<<(tbpm?"KPM TBPM photon records: computed = ":(fastcheb?"KPM FastCheb photon records: computed = ":
        (cpu_grid_used?"KPM exact two-energy grid records: computed = ":"KPM optics moment tables: computed = ")))<<computed<<", reused = "<<reused;
    if(tbpm && tbpm_transform)summary<<"; Gaussian sigma = "<<tbpm_transform->data().sigma<<" eV.";
    else summary<<"; approximate Jackson energy width = "<<minimum_resolution<<" to "<<maximum_resolution<<" eV per energy axis.";
    Messages::info(summary.str());
    const auto open=[&](const std::string& name){
      std::ofstream out(directory+"/"+name);if(!out)throw std::runtime_error("Cannot write "+name);
      out.exceptions(std::ios::badbit|std::ios::failbit);out<<std::setprecision(16);
      out<<"# Independent-electron interband KPM; energies in eV; no extra spin degeneracy factor.\n"
         <<"# method: "<<o.method<<(fastcheb?" (experimental finite-frequency extension)":"")<<"\n"
         <<"# num_energy_bins: "<<o.initial_bins<<' '<<o.final_bins<<(tbpm?" (unused by TBPM)":"")<<"\n";
      if(adaptive)out<<"# k_quadrature: nested_IAI_G3_K7; common probes; broadened auxiliary spectra\n"
          <<"# k_quadrature_converged: "<<(adaptive_result.converged?"true":"false")
          <<"\n# k_relative_tolerance: "<<o.k_tolerance<<"\n# k_evaluations: "<<adaptive_evaluations<<"\n";
      if(adaptive && edge_refinement) {
        const auto& edge=*edge_refinement;
        out<<"# k_refinement_target: "<<o.k_refinement_target<<"\n# k_refinement_stage: "<<edge.stage
            <<"\n# estimated_optical_onset_eV: "<<edge.onset<<"\n# optical_onset_status: "<<edge.status
            <<"\n# onset_resolution_eV: "<<edge.resolution
            <<"\n# band_edge_stable: "<<(edge.edge_stable?"true":"false")
            <<"\n# refinement_frontier_eV: "<<edge.frontier<<"\n";
      }
      if(tbpm && tbpm_transform) {
        const auto& d=tbpm_transform->data();
        out<<"# broadening: Gaussian time window; sigma_eV: "<<d.sigma
            <<"\n# time_step_fs: "<<d.dt*0.6582119569509067
            <<"\n# time_samples_per_direction: "<<d.steps<<"\n# FFT_size: "<<d.fft_size
            <<"\n# propagator_orders: "<<d.orders
            <<"\n# finite_M_window_weight: squared Jackson interval filters\n"
            <<"# Fourier_backend: "<<(_use_gpu?"CUDA/cuFFT":"CPU radix-2")<<"\n";
      }
      if(fastcheb)out<<"# quadrature: exact overlaps of constant vector bin averages\n"
          <<"# common_energy_step_eV: "<<std::min((o.valence[1]-o.valence[0])/o.initial_bins,
              (o.conduction[1]-o.conduction[0])/o.final_bins)
          <<"\n# FFT_backend: "<<(_use_gpu?"CUDA/cuFFT":"CPU")<<"\n";
      out<<"# polarization: ";
      if(o.isotropic)out<<"isotropic (xx+yy+zz)/3\n";
      else out<<o.polarization[0]<<' '<<o.polarization[1]<<' '<<o.polarization[2]<<" (real, normalized)\n";
      out<<"# cell_volume_m3: "<<volume<<"\n# valence_window_eV: "<<o.valence[0]<<' '<<o.valence[1]
         <<"\n# conduction_window_eV: "<<o.conduction[0]<<' '<<o.conduction[1]
         <<"\n# num_moments: "<<o.moments<<"\n# num_random_vectors: "<<o.probes
         <<(reconstruct_net?"\n# negative_net_bins: ":"\n# negative_forward_bins: ")<<negative_forward;
      if(reconstruct_net)out<<" (signed net density, negative values can indicate gain)";
      out<<"\n# negative_transition_bins: "<<negative<<" (finite-probe values are not clipped)"
         <<"\n# negative_emission_bins: "<<negative_emission<<" (finite-probe/filter values are not clipped)\n";
      return out;
    };
    if(_plot_optical_transitions) {
      auto out=open("kpm_optical_transitions.dat");
      out<<"# Occupation-independent velocity matrix-element density, per physical cell volume.\n"
         <<"# columns: E_initial_eV E_final_eV E_photon_eV Phi_[(m/s)^2/(m^3_eV^2)]\n"
         <<"# Blank line after each initial-energy row; final energy varies fastest.\n";
      for(int i=0;i<o.initial_bins;++i) {
        const double ei=o.valence[0]+(i+0.5)*di;
        for(int j=0;j<o.final_bins;++j) {
          const double ef=o.conduction[0]+(j+0.5)*df;
          out<<ei<<' '<<ef<<' '<<ef-ei<<' '<<density[std::size_t(j)*o.initial_bins+i]<<'\n';
        }
        out<<'\n';
      }
      out.close();
    }
    if(_plot_optical_absorption || _plot_optical_gain || _plot_spontaneous_emission) {
      std::ofstream absorption,gain,emission;
      const auto occupancy_header=[&](std::ofstream& out){
        out<<(tbpm?"# carrier_occupation: applied before Gaussian time-window broadening, once per transition.\n":
            "# carrier_occupation: applied before Jackson broadening, once per transition.\n");
        out<<"# occupation: "<<(o.ground_state?"filled_VB_empty_CB":(o.auto_fermi?"equilibrium_auto":"specified_fermi"))
           <<"\n# temperature_K: "<<o.temperature<<'\n';
        if(!o.ground_state)out<<"# mu_valence_eV: "<<o.mu_v<<"\n# mu_conduction_eV: "<<o.mu_c<<'\n';
        if(o.ground_state || o.auto_fermi)out<<"# electron_density_cm^-3: "<<o.electron_density
            <<"\n# hole_density_cm^-3: "<<o.hole_density<<'\n';
        if(o.auto_fermi)out<<"# ionized_doping_cm^-3: "<<o.ionized_doping
            <<"\n# log_electron_density_cm^-3: "<<o.log_electron_density
            <<"\n# log_hole_density_cm^-3: "<<o.log_hole_density
            <<"\n# fermi_sampling_error_eV: "<<o.fermi_sampling_error<<'\n';
        out<<"# refractive_index: "<<o.refractive_index<<" (prescribed, real, frequency independent)\n";
      };
      if(_plot_optical_absorption) {
        absorption=open("kpm_optical_absorption.dat");occupancy_header(absorption);
        absorption<<"# Net absorption includes stimulated emission; negative alpha indicates gain.\n"
                  <<"# columns: E_photon_eV sigma1_S_per_m epsilon2 alpha_cm_inverse\n";
      }
      if(_plot_optical_gain) {
        gain=open("kpm_optical_gain.dat");occupancy_header(gain);
        gain<<"# gain = -alpha; positive means stimulated amplification.\n# columns: E_photon_eV gain_cm_inverse\n";
      }
      if(_plot_spontaneous_emission) {
        emission=open("kpm_spontaneous_emission.dat");occupancy_header(emission);
        emission<<"# carrier_filter_precision_warning: "<<(weak_emission?"true":"false")<<'\n';
        emission<<(o.isotropic?"# Total spontaneous emission, integrated over directions and polarizations.\n# columns: E_photon_eV photons_per_s_cm3_eV power_W_per_cm3_eV\n":
            "# Differential spontaneous emission per solid angle and selected polarization.\n# columns: E_photon_eV photons_per_s_cm3_eV_sr power_W_per_cm3_eV_sr\n");
      }
      for(int i=0;i<o.photon_points;++i) {
        const double photon=o.photon[0]+(double(i)/(o.photon_points-1))*(o.photon[1]-o.photon[0]);
        const auto integrals=photon_output?std::make_pair(net.empty()?0.0:net[std::size_t(i)+1],
            emission_density.empty()?0.0:emission_density[std::size_t(i)+1]):
            photon_integrals(net,_plot_spontaneous_emission?emission_density:empty,o,photon);
        const auto p=optical_photon(photon,integrals.first,integrals.second,o);
        if(absorption.is_open())absorption<<photon<<' '<<p.sigma<<' '<<p.epsilon2<<' '<<p.alpha<<'\n';
        if(gain.is_open())gain<<photon<<' '<<-p.alpha<<'\n';
        if(emission.is_open())emission<<photon<<' '<<p.rate<<' '<<p.power<<'\n';
      }
      if(absorption.is_open())absorption.close();
      if(gain.is_open())gain.close();
      if(emission.is_open())emission.close();
    }
    if(mpi_queue) {
      mpi_queue->finish();Messages::info(mpi_queue->summary());
    }
    if(writer)try {
      kpm::timed_cache([&] { writer->checkpoint(true); });
      Messages::info("KPM optics cache saved to "+cache_path+"; "+writer->statistics());
    }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
    std::string outputs;
    if(_plot_optical_transitions)outputs+=" kpm_optical_transitions.dat";
    if(_plot_optical_absorption)outputs+=" kpm_optical_absorption.dat";
    if(_plot_spontaneous_emission)outputs+=" kpm_spontaneous_emission.dat";
    if(_plot_optical_gain)outputs+=" kpm_optical_gain.dat";
    if(adaptive) {
      outputs+=" kpm_optics_k_quadrature.dat kpm_optics_iai_progress.dat";
      if(live_frame) {
        if(_plot_optical_absorption)outputs+=" kpm_optical_absorption_live.dat";
        if(_plot_optical_gain)outputs+=" kpm_optical_gain_live.dat";
        if(_plot_spontaneous_emission)outputs+=" kpm_spontaneous_emission_live.dat";
      }
    }
    Messages::info("KPM optics outputs:"+outputs);
    Messages::info("KPM optics completed in "+std::to_string(std::chrono::duration<double>(
        std::chrono::steady_clock::now()-started).count())+" s.");
  });
}

void Kpm::solve_equilibrium_fermi(const std::vector<KPoint>& points,double volume,double weight_sum,
    double center,double half)
{
  const auto& comm=_hamiltonian->get_communicator();const bool root=comm.rank()==0;
  auto& o=_optics;
  const auto on_root=[&](const auto& operation){
    std::string failure;
    if(root)try{operation();}catch(const std::exception& e){failure=e.what();}
    comm.broadcast(failure);if(!failure.empty())throw SolveFailedException(failure);
  };
  const auto began=std::chrono::steady_clock::now();
  const auto write_carriers=[&]{
    std::ofstream out(get_output_directory()+"/kpm_optics_carriers.dat");
    if(!out)throw std::runtime_error("Cannot write kpm_optics_carriers.dat.");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(16)<<"# Equilibrium carrier traces directly from H; no DOS reconstruction.\n"
        <<"# temperature_K: "<<o.temperature<<"\n# ionized_doping_cm^-3: "<<o.ionized_doping
        <<"\n# fermi_sampling_error_eV: "<<o.fermi_sampling_error
        <<"\n# ln_n_cm^-3: "<<o.log_electron_density<<"\n# ln_p_cm^-3: "<<o.log_hole_density
        <<"\n# columns: Fermi_eV n_cm^-3 p_cm^-3\n"<<o.mu_c<<' '<<o.electron_density<<' '<<o.hole_density<<'\n';
    out.close();
  };
  on_root([&]{Messages::info("KPM auto Fermi: band-projected matrix-function traces; no DOS reconstruction; neutrality n-p = "+
      std::to_string(o.ionized_doping)+" cm^-3.");});
  if(o.temperature==0) {
    // In a gapped neutral ground state all chemical potentials in the gap
    // have the same occupations. Report a convention, not a unique solution.
    o.mu_v=o.mu_c=0.5*o.valence[1]+0.5*o.conduction[0];
    o.electron_density=o.hole_density=0;
    o.log_electron_density=o.log_hole_density=-std::numeric_limits<double>::infinity();
    on_root([&]{
      std::ostringstream result;
      result<<std::setprecision(12)<<"Fermi: E = "<<o.mu_c<<" eV\nCarriers: n = 0 cm^-3, p = 0 cm^-3\n"
          <<"Auto Fermi: T=0 intrinsic gap; separator midpoint convention (Fermi is not unique).";
      Messages::info(result.str());
      write_carriers();
    });
    return;
  }
  std::vector<double> coefficients;
  on_root([&]{
    const auto mask=[&](double energy){return kpm::occupation_detail::band_step(
        (o.conduction[0]-energy)/(o.conduction[0]-o.valence[1]));};
    coefficients=kpm::occupation_detail::approximate(mask,center,half,0);
    kpm::progress("KPM auto Fermi: shared band filter orders = "+std::to_string(coefficients.size()));
  });
  int requested=std::min(64,o.fermi_max_steps);
  for(;;) {
    std::vector<kpm::CarrierNode> fine,coarse;
    double rejected_fraction=0,projection_floor=0;
    bool invariant_subspaces=true;
    int dimension=0,probes=0;
    OpticalHistory basis;
    for(std::size_t k=0;k<points.size();++k) {
      std::vector<int> rows,columns;std::vector<Complex> values;
      const int n=assemble_csr(points[k].cartesian,rows,columns,values);
      on_root([&]{
        if(dimension && n!=dimension)throw std::runtime_error("Hamiltonian dimension changed during auto Fermi.");
        dimension=n;
        auto h=full_matrix(n,rows,columns,values);
        const auto range=optical_bounds(h);
        if(std::abs(range.first-center)+range.second>half*(1+1e-12))
          throw std::runtime_error("Optical spectral bounds changed during auto Fermi.");
        scale_hamiltonian(h,center,half);
        probes=(!o.fermi_probes_explicit && n<=64)?n:std::min(o.fermi_probes,n);
        const int steps=std::min(n,requested);
        if(16.0*n*10>o.workspace_mb*1024*1024)
          throw std::runtime_error("optics.workspace_mb cannot hold automatic Fermi work vectors.");
        // Conservative leakage scale for an incomplete projected Krylov space.
        projection_floor=std::max(projection_floor,n/(volume*1e6)*std::pow(
            64*std::numeric_limits<double>::epsilon()*coefficients.size(),2));
        std::vector<double> diagonal(std::size_t(steps)*2*probes),off(diagonal.size()),mass(2*probes);
        std::vector<int> counts(2*probes);
        const auto key=optical_key(points[k].cartesian,0);
        kpm::Fingerprint random;random.add(o.seed);random.append(key.data(),sizeof(key));
        const auto seed=static_cast<std::int64_t>(random.value()&UINT64_C(0x7fffffffffffffff))|INT64_C(1);
        std::array<char,512> error{};
        kpm::PhaseTimer carrier_time(kpm::CarrierWall);
        const int status=basis.run(get_output_directory(),"auto Fermi",n,steps,
            o.workspace_mb*1024*1024-16.0*n*10,[&](void* data){
          return kpm_carrier_lanczos(n,h.rows.data(),h.columns.data(),h.values.data(),
              coefficients.size(),coefficients.data(),steps,probes,seed,_use_gpu,data,
              diagonal.data(),off.data(),mass.data(),counts.data(),error.data(),error.size());
        });
        carrier_time.stop();
        if(status)throw std::runtime_error(error[0]?error.data():"Automatic Fermi Lanczos failed (allocation or non-finite result).");
        for(int probe=0;probe<probes;++probe)for(int band=0;band<2;++band) {
          const int id=2*probe+band,length=counts[id];
          if(length==0 || mass[id]<=0)continue;
          const auto offset=std::size_t(steps)*id;
          // Exact invariant-subspace breakdown or a complete basis needs no
          // artificial truncation when checking the nested quadrature.
          const bool invariant=length<steps || length==n;
          invariant_subspaces=invariant_subspaces && invariant;
          const int previous=invariant?length:std::max(1,length/2);
          const double log_weight=std::log(points[k].weight/weight_sum)-std::log(probes)-std::log(volume*1e6)+
              std::log(mass[id])+(probes==n?std::log(n):0.0);
          const auto append=[&](int size,std::vector<kpm::CarrierNode>& target){
            std::vector<double> nodes(size),weights(size);
            if(kpm_carrier_quadrature(size,diagonal.data()+offset,off.data()+offset,nodes.data(),weights.data()))
              throw std::runtime_error("Small Lanczos quadrature eigensolve failed.");
            double rejected=0;
            for(int j=0;j<size;++j) {
              const double energy=center+half*nodes[j];
              if(!std::isfinite(energy) || !std::isfinite(weights[j]) || weights[j]<0)
                throw std::runtime_error("Invalid carrier quadrature node or weight.");
              const bool outside=band==0?energy>o.valence[1]:energy<o.conduction[0];
              if(outside){rejected+=weights[j];continue;}
              if(weights[j]>0)target.push_back({energy,log_weight+std::log(weights[j]),band,probe});
            }
            // Compare leakage with the original probe mass, not the norm of
            // a possibly empty projected band (e.g. a CB-only basis orbital).
            const double original_mass=probes==n?1.0:double(n);
            rejected_fraction=std::max(rejected_fraction,rejected*mass[id]/original_mass);
          };
          const auto first=fine.size();
          append(length,fine);
          if(steps==n)continue; // In this case all nested quadratures coincide.
          if(previous==length)coarse.insert(coarse.end(),fine.begin()+first,fine.end());
          else append(previous,coarse);
        }
        if(k==0 || k+1==points.size())kpm::progress("KPM auto Fermi: "+std::to_string(requested)+
            " Lanczos steps; k-point "+std::to_string(k+1)+"/"+std::to_string(points.size())+".");
      });
    }
    int converged=0;
    std::string reason;
    on_root([&]{
      try {
        if(rejected_fraction>1e-10)throw std::runtime_error(
            "band projection/quadrature has appreciable weight outside its band; the declared separator must be inside an empty gap");
        const auto result=kpm::neutral_fermi(fine,o);
        const auto previous=invariant_subspaces?result:kpm::neutral_fermi(coarse,o);
        const auto comparison=invariant_subspaces?result:kpm::carrier_population(coarse,result.mu,kb_ev*o.temperature);
        if(!invariant_subspaces && projection_floor>0) {
          const double thermal=kb_ev*o.temperature,log_floor=std::log(projection_floor);
          // Only leakage inside the accepted band can contribute. Its Fermi
          // occupation is bounded by the value at the declared band boundary.
          const double electron_floor=log_floor+kpm::log_fermi(o.conduction[0],result.mu,thermal);
          const double hole_floor=log_floor+kpm::log_fermi(-o.valence[1],-result.mu,thermal);
          if(result.log_n<electron_floor || result.log_p<hole_floor)
            throw std::runtime_error("carrier density is below the conservative projected-Krylov precision scale");
        }
        if(std::abs(result.mu-previous.mu)>o.fermi_tolerance ||
            std::abs(result.log_n-comparison.log_n)>std::log1p(o.density_tolerance) ||
            std::abs(result.log_p-comparison.log_p)>std::log1p(o.density_tolerance))
          throw std::runtime_error("nested carrier quadratures have not converged");
        o.mu_v=o.mu_c=result.mu;o.log_electron_density=result.log_n;o.log_hole_density=result.log_p;
        o.electron_density=std::exp(result.log_n);o.hole_density=std::exp(result.log_p);
        o.fermi_sampling_error=probes==dimension?0:kpm::carrier_sampling_error(fine,result,probes,kb_ev*o.temperature);
        std::ostringstream line;line<<std::setprecision(12)<<"Fermi: E = "<<result.mu<<" eV\n"
            <<"Carriers: n = "<<o.electron_density<<" cm^-3, p = "<<o.hole_density<<" cm^-3\n";
        line<<"Auto Fermi: quadrature converged; stochastic Fermi standard error estimate = "<<o.fermi_sampling_error
            <<" eV, Lanczos cap = "<<std::min(dimension,requested)<<", probes = "<<probes<<(probes==dimension?" (complete basis).":".");
        Messages::info(line.str());
        if(std::isfinite(o.fermi_sampling_error) && o.fermi_sampling_error>o.fermi_tolerance)
          Messages::info("KPM auto Fermi: sampling uncertainty exceeds the numerical root tolerance; increase fermi_num_random_vectors to reduce it.");
        if(o.electron_density==0 || o.hole_density==0)
          Messages::info("KPM auto Fermi: a density is below the floating-point output range; logarithmic densities remain available in the header.");
        converged=1;
      }catch(const std::exception& e){reason=e.what();}
    });
    comm.broadcast(converged);comm.broadcast(reason);
    if(converged)break;
    int exhausted=root?int(invariant_subspaces):0;comm.broadcast(exhausted);
    if(exhausted || requested>=o.fermi_max_steps)throw SolveFailedException("KPM automatic Fermi failed: "+reason+
        ". Increase fermi_max_lanczos_steps or check temperature, band separator and ionized_doping.");
    if(root)kpm::progress("KPM auto Fermi refinement: "+reason+".");
    requested=std::min(o.fermi_max_steps,2*requested);
  }
  comm.broadcast(o.mu_v);comm.broadcast(o.mu_c);
  comm.broadcast(o.electron_density);comm.broadcast(o.hole_density);
  comm.broadcast(o.log_electron_density);comm.broadcast(o.log_hole_density);comm.broadcast(o.fermi_sampling_error);
  on_root([&]{
    write_carriers();
    Messages::info("KPM auto Fermi prepass completed in "+std::to_string(std::chrono::duration<double>(
        std::chrono::steady_clock::now()-began).count())+" s.");
  });
}
