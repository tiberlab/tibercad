// CPU FastCheb reference driver copied from 14ab2172a8a94b3f86291ac883f728e0158d699c.
// Helpers and complete solve body are unchanged except for the entry-point name.
// Keep current two-energy/GPU optics in KpmOptics.cpp; do not merge changes here
// until their numerical behavior and performance have been compared.
/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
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
}

namespace {
using Complex = libMesh::Complex;
constexpr double pi = 3.1415926535897932384626433832795;
constexpr double ev_j = 1.602176634e-19, hbar = 1.054571817e-34;
constexpr double epsilon0 = 8.8541878128e-12, light = 299792458.0;
constexpr double kb_ev = 8.617333262145e-5;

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

void Kpm::solve_fastcheb_cpu_reference()
{
  const auto& comm=_hamiltonian->get_communicator();
  const bool root=comm.rank()==0;
  auto& o=_optics;
  const int channels=o.isotropic?3:1;
  const bool fastcheb=o.method=="fastcheb";
  const bool need_net=_plot_optical_absorption || _plot_optical_gain;
  const auto directory=get_output_directory();
  const auto started=std::chrono::steady_clock::now();
  const auto on_root=[&](const auto& operation){
    std::string failure;
    if(root)try{operation();}catch(const std::exception& e){failure=e.what();}
    comm.broadcast(failure);
    if(!failure.empty())throw SolveFailedException(failure);
  };
  double volume=0;
  on_root([&]{
    if(o.workspace_auto) {
      // Photon records are small. Two-energy retains one working table and
      // up to three accumulated weights; reserve these before choosing RAM.
      const double reserved=fastcheb?8.0*(o.photon_points+1)*4:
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
    Messages::info(std::string(fastcheb?"KPM optics: experimental FastCheb photon contraction; polarization = ":
        "KPM optics: two-energy Jackson KPM; polarization = ")+
        (o.isotropic?"isotropic":"selected")+"; spatial symmetry reduction disabled.");
    if(o.photon[0]<o.conduction[0]-o.valence[1] || o.photon[1]>o.conduction[1]-o.valence[0])
      Messages::info("KPM optics: photon energies outside the supplied initial/final window differences have zero contribution from these windows.");
    if(o.ground_state)Messages::info("KPM optics occupation: filled VB / empty CB; no Fermi solve; spontaneous emission is zero.");
    if((need_net || _plot_spontaneous_emission) && !o.ground_state) {
      kpm::progress("KPM optics: populations applied to interband transitions before Jackson broadening.");
      if(_plot_spontaneous_emission && o.mu_c==o.mu_v)Messages::info("KPM emission: equilibrium thermal emission (one Fermi level); no carrier injection is assumed.");
    }
    if(_plot_spontaneous_emission)Messages::info(o.isotropic ?
        "KPM optics emission: isotropic average; output is integrated over emission directions and polarizations." :
        "KPM optics emission: selected real polarization; output is differential per solid angle and polarization.");
  });
  std::vector<Tetrahedron> unused;
  const auto points=build_k_grid(unused,true,"optics");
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
    Messages::info("KPM optics integration k-points: "+std::to_string(points.size())+
        "; Jackson order count = "+std::to_string(o.moments)+".");
  });

  if(o.auto_fermi && o.temperature==0)solve_equilibrium_fermi(points,volume,weight_sum,0,1);

  // At positive T the required directions are independent of the Fermi level.
  // Solve neutrality after establishing a shared energy scale below.
  const bool filled=o.ground_state || (o.temperature==0 && o.mu_v>o.valence[1] && o.mu_c<o.conduction[0]);
  const bool no_reverse=filled || (o.temperature==0 && (o.mu_v>o.valence[1] || o.mu_c<o.conduction[0]));
  const std::array<bool,3> need{{_plot_optical_transitions || (need_net && filled),
      need_net && !filled,(_plot_spontaneous_emission || need_net) && !no_reverse}};
  const bool reconstruct_net=need_net && need[forward_index] && !_plot_spontaneous_emission;
  on_root([&]{
    for(int kind=0;kind<3;++kind)if(need[kind] && (kind!=reverse_index || !reconstruct_net))
      densities[kind].assign(fastcheb?std::size_t(o.photon_points)+1:std::size_t(o.initial_bins)*o.final_bins,0);
  });
  // Assembly is collective. All numerical work below is on the provider root.
  bool common=false;
  double common_center=0,common_half=0;
  const auto read_h=[&](const libMesh::Point& k,OpticalMatrix& h,kpm::Fingerprint& hash,double& center,double& half,bool scale=true){
    std::vector<int> rows,cols;std::vector<Complex> values;
    const int n=assemble_csr(k,rows,cols,values);
    on_root([&]{h=full_matrix(n,rows,cols,values);hash=kpm::Fingerprint();hash_matrix(hash,h);
      const auto local=optical_bounds(h);
      center=common?common_center:local.first;half=common?common_half:local.second;
      if(common && std::abs(local.first-center)+local.second>half*(1+1e-12))
        throw std::runtime_error("Optical spectral bounds changed after prepass.");
      if(scale)scale_hamiltonian(h,center,half);});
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
  const auto cache_path=directory+(fastcheb?"/kpm_optics_fastcheb_cache.bin":"/kpm_optics_cache.bin");
  bool saving=o.save_cache!="none";
  std::unique_ptr<kpm::MomentFileLock> lock;
  std::unique_ptr<kpm::MomentFileWriter> writer;
  OpticalHistory history;
  std::unique_ptr<kpm::FastCheb> fast_transform;
  int fast_batch=1;
  double history_budget=0;
  std::set<kpm::MomentKey> stored;
  const auto disable_cache=[&](const std::string& reason){
    // Destroy the incomplete staging file; never replace the previous cache.
    writer.reset();lock.reset();stored.clear();saving=false;
    Messages::info("WARNING: KPM optics cache saving disabled: "+reason+
        "; existing cache preserved; optical calculation and spectrum output continue.");
  };
  std::vector<double> moments;
  std::size_t reused=0,computed=0;
  std::array<std::unique_ptr<kpm::OccupationFilters>,3> filters;
  double relative_emission_mass=0;
  bool has_emission_operator=false;
  int dimension=0,tile=1;
  double minimum_resolution=std::numeric_limits<double>::infinity(),maximum_resolution=0;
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
      on_root([&]{
        if(!refresh_first)scale_hamiltonian(preflight,center,half);
        kpm::Fingerprint system;
        const std::string version=fastcheb?"KPM-optics-fastcheb-v1-bin-overlap":"KPM-optics-v4-projected-Jackson";
        if(common){system.add(common_center);system.add(common_half);}
        system.add(o.valence[1]);system.add(o.conduction[0]);
        if(fastcheb) {
          system.add(o.moments);system.add(o.initial_bins);system.add(o.final_bins);
          for(double e:o.valence)system.add(e);
          for(double e:o.conduction)system.add(e);
          for(double e:o.photon)system.add(e);
          system.add(o.photon_points);
        }
        system.append(version.data(),version.size());system.add(o.isotropic);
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
          config={system.value(),o.seed,0,0,fastcheb?o.photon_points+1:o.moments*o.moments,o.probes,_use_gpu?1:0,dimension};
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
          if(o.temperature==0 && !filled)Messages::info("KPM optics: T=0 steps use Jackson polynomial filters. Check convergence in num_moments.");
        }
        if(saving)try {
          lock=std::make_unique<kpm::MomentFileLock>(directory+(fastcheb?"/.kpm_optics_fastcheb_cache.lock":"/.kpm_optics_cache.lock"));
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
      });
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
      on_root([&]{
        if(!saving){lock.reset();return;}
        // Atomic replacement needs the complete new file beside the old one.
        // Count the union for append; explicit input caches contribute only
        // records requested on this run, not their unrelated old grid points.
        const kpm::MomentFileReader* previous=nullptr;
        if(o.save_cache=="append")for(const auto& source:sources)
          if(source.previous && source.reader)previous=source.reader.get();
        std::set<kpm::MomentKey> requested;
        for(const auto& point:points)for(int channel=0;channel<channels;++channel) {
          if(need[bare_index])requested.insert(optical_key(point.cartesian,channel));
          for(int kind=1;kind<3;++kind)if(need[kind])
            requested.insert(population_key(point.cartesian,channel,o,kind));
        }
        std::uint64_t records=previous?previous->size():0;
        for(const auto& key:requested)if(!previous || !previous->find(key))++records;
        const auto bytes=kpm::MomentFileWriter::bytes_for_records(config,records);
        std::error_code error;
        const auto space=std::filesystem::space(directory,error);
        if(!error) {
          std::ostringstream storage;
          storage<<"KPM optics cache storage: records = "<<records<<", new temporary file = "
              <<std::setprecision(5)<<double(bytes)/(1024*1024*1024)<<" GiB, available = "
              <<double(space.available)/(1024*1024*1024)<<" GiB; existing cache is retained until atomic replacement.";
          Messages::info(storage.str());
          if(bytes>space.available) {
            disable_cache("insufficient free disk space for the new temporary cache (needs "+
                std::to_string(bytes)+" bytes; available "+std::to_string(space.available)+" bytes)");
            return;
          }
        }else Messages::info("WARNING: KPM optics cache free-space check unavailable: "+error.message()+
            "; cache I/O failures will disable saving and preserve the old cache.");
        try {
          writer=kpm::timed_cache([&] { return std::make_unique<kpm::MomentFileWriter>(cache_path,config); });
          if(o.save_cache=="append")for(auto& source:sources)if(source.previous && source.reader) {
            std::string read_failure;
            source.reader->for_each_record([&](const auto& key,const auto& record){
              if(!read_failure.empty())return;
              try {kpm::timed_cache([&] { source.reader->read(key,moments); });}
              catch(const std::exception& e) {read_failure=e.what();return;}
              kpm::timed_cache([&] { writer->append(key,record,moments); });stored.insert(key);
            });
            if(!read_failure.empty()) {
              disable_cache("cannot read existing cache during append: "+read_failure);
              source.reader.reset();break;
            }
          }
        }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
      });
      Tables sums;
      bool cpu_sum=false;
      struct DeviceSums {
        bool active=false;
        ~DeviceSums(){if(active)kpm_optical_gpu_end();}
      } device_sums;
      on_root([&]{
        for(int kind=0;kind<3;++kind)if(need[kind])
          sums[kind].assign(config.orders,0);
        const double all_probe_bytes=16.0*dimension*(double(o.moments)*(2.0*o.probes+1)+8.0*o.probes);
        cpu_sum=!_use_gpu && !fastcheb && !writer && sources.empty() &&
            all_probe_bytes<=o.workspace_mb*1048576.0;
        if(cpu_sum)Messages::info("KPM optics: accumulate CPU moments directly in weighted totals.");
        // Keep cache records byte-compatible. Device reduction is optional
        // and only used for fresh, weighted, resident two-energy runs.
        const double fused_bytes=16.0*dimension*o.probes*(2.0*o.moments+1+(dimension>64?4:0))+
            8.0*(double(config.orders)+o.probes);
        if(_use_gpu && !fastcheb && !writer && sources.empty() &&
            fused_bytes<=0.5*o.workspace_mb*1048576.0) {
          int mask=0;for(int kind=0;kind<3;++kind)if(need[kind])mask|=1<<kind;
          device_sums.active=kpm_optical_gpu_begin(config.orders,mask,o.workspace_mb)!=0;
          if(device_sums.active)
            Messages::info("KPM optics: accumulate weighted moments on CUDA; download totals once per weight.");
        }
      });
      struct PendingOptical {
        OpticalMatrix h,p;
        const kpm::OccupationFilters* filter;
        std::int64_t seed,tag;
        int kind;
        double factor;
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
      const auto flush_records=[&]{
        if(pending.empty())return;
        kpm::PhaseTimer optical_time(kpm::OpticalWall);
        std::vector<kpm::OpticalBatchRecord> records(pending.size());
        for(std::size_t j=0;j<pending.size();++j) {
          const auto& job=pending[j];auto& d=records[j];
          d.hr=job.h.rows.data();d.hc=job.h.columns.data();d.hv=job.h.values.data();
          d.pr=job.p.rows.data();d.pc=job.p.columns.data();d.pv=job.p.values.data();
          d.initial=job.filter->initial.data();d.final=job.filter->final.data();
          d.ni=int(job.filter->initial.size());d.nf=int(job.filter->final.size());
          d.kind=job.kind;d.seed=job.seed;d.factor=job.factor;d.operator_tag=job.tag;
        }
        auto consume=[&](int index,double mass){
          const auto& job=pending.at(std::size_t(index));
          if(fastcheb) {
            kpm::PhaseTimer fft(kpm::FastChebTransform);
            auto result=fast_transform->finish(mass,o.probes);fft.stop();
            kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
            kpm_optical_add(config.orders,job.factor,result.data(),sums[job.kind].data());
          }
          update_mass(job,mass/o.probes);
        };
        const auto callback=[](int index,double mass,void* state){
          (*static_cast<decltype(consume)*>(state))(index,mass);
        };
        std::array<char,512> error{};
        int cpu_pitch=0;
        bool cpu_projected=false;
        auto cpu_prepare=[&](int count,int rows,const void* left,const void* right){
          kpm::PhaseTimer fft(kpm::FastChebTransform);
          cpu_pitch=count*rows;
          cpu_projected=fast_transform->project_batch(cpu_pitch,
              static_cast<const Complex*>(left),static_cast<const Complex*>(right));
        };
        const kpm::OpticalCpuPrepare cpu_prepare_callback=[](int count,int rows,const void* left,const void* right,void* state){
          (*static_cast<decltype(cpu_prepare)*>(state))(count,rows,left,right);
        };
        auto cpu_consume=[&](int index,double mass,const void* left,const void* right){
          if(fastcheb) {
            kpm::PhaseTimer fft(kpm::FastChebTransform);
            fast_transform->reset();fast_transform->add(dimension*o.probes,
                static_cast<const Complex*>(left),static_cast<const Complex*>(right),
                cpu_pitch,cpu_projected?cpu_pitch:0,index*dimension*o.probes);
            kpm_profile_count(kpm::FastChebRows,static_cast<long long>(dimension)*o.probes);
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
                records.data(),o.workspace_mb,fastcheb?1:0,targets.data(),
                fastcheb?cpu_prepare_callback:nullptr,&cpu_prepare,cpu_callback,&cpu_consume,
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
            if(fastcheb)result=fast_photon_record(*fast_transform,history,directory,job.h,job.p,o,*job.filter,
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
            if(fastcheb || !_use_gpu || !kpm_optical_gpu_consumed()) {
              kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
              kpm_optical_add(config.orders,job.factor,moments.data(),sums[job.kind].data());
            }
            update_mass(job,moments[0]);
          }
        }else if(status)throw std::runtime_error(error[0]?error.data():"Optical record batch failed.");
        pending.clear();pending_bytes=0;
      };
      const auto configure_batches=[&](int maximum_row){
        if(!writer && sources.empty() &&
            (!_use_gpu || (dimension<=64 && (fastcheb || device_sums.active)))) {
          batch_capacity=_use_gpu?
              kpm_optical_gpu_batch_capacity(dimension,o.moments,o.probes,o.workspace_mb,fastcheb?1:0,maximum_row):
              kpm_optical_cpu_batch_capacity(dimension,o.moments,o.probes,o.workspace_mb,fastcheb?1:0,
                  int(std::count(need.begin(),need.end(),true)));
          // Do not reserve a full batch for a smaller requested mesh.
          const auto requested=std::min<std::size_t>(batch_capacity,points.size())*channels*
              std::count(need.begin(),need.end(),true);
          batch_capacity=int(std::min<std::size_t>(batch_capacity,requested));
          batch_scope.active=batch_capacity>1;
          if(batch_scope.active)pending.reserve(batch_capacity);
          if(batch_scope.active)Messages::info(std::string("KPM optics: ")+(_use_gpu?"CUDA":"CPU")+
              " record batch capacity = "+std::to_string(batch_capacity)+
              (_use_gpu?"; recurrences share one launch.":"; record/probe tasks share one CPU team."));
        }
      };
      on_root([&]{if(!_use_gpu)configure_batches(0);});
      for(std::size_t k=0;k<points.size();++k) {
        OpticalMatrix h;kpm::Fingerprint h_hash;double c=0,a=0;
        if(k==0 && !refresh_first) {
          h=std::move(preflight);h_hash=unused_hash;c=center;a=half;
        }else read_h(points[k].cartesian,h,h_hash,c,a);
        on_root([&]{
          if(h.n!=dimension)throw std::runtime_error("Hamiltonian dimension changed across the optical k-grid.");
          if(k==0 && _use_gpu && dimension<=64) {
            int maximum_row=0;
            for(int row=0;row<dimension;++row)maximum_row=std::max(maximum_row,h.rows[row+1]-h.rows[row]);
            configure_batches(maximum_row);
          }
          minimum_resolution=std::min(minimum_resolution,pi*a/o.moments);
          maximum_resolution=std::max(maximum_resolution,pi*a/o.moments);
          std::ostringstream line;line<<"KPM optics k-point ("<<points[k].scaled(0)<<", "<<points[k].scaled(1)<<", "
            <<points[k].scaled(2)<<") ("<<k+1<<'/'<<points.size()<<")";kpm::progress(line.str());
        });
        for(int channel=0;channel<channels;++channel) {
          OpticalMatrix p;
          read_operator(points[k].cartesian,channel,root?h.n:0,p);
          on_root([&]{
            auto hash=h_hash;hash_matrix(hash,p);
            kpm::MomentFileRecord record;record.hamiltonian=hash.value();record.center=c;record.half_width=a;
            record.dimension=dimension;
            for(int axis=0;axis<3;++axis)record.folded_k[axis]=points[k].cartesian(axis);
            for(int kind=0;kind<3;++kind) {
              if(!need[kind])continue;
              const auto key=kind==bare_index?optical_key(points[k].cartesian,channel):
                  population_key(points[k].cartesian,channel,o,kind);
              const double factor=points[k].weight/(weight_sum*channels);
              if(device_sums.active)kpm_optical_gpu_select(kind,factor);
              bool found=false,record_reduced=false;
              for(auto& source:sources) {
                if(!source.reader)continue;
                const auto* old=source.reader->find(key);
                if(!old)continue;
                try {
                  if(old->dimension!=dimension || old->hamiltonian!=record.hamiltonian || old->center!=c || old->half_width!=a)
                    throw std::runtime_error("H(k), optical operator, dimension or scaling changed at a requested k-point");
                  const auto reason=source.reader->incompatibility(key,config);
                  if(!reason.empty())throw std::runtime_error(reason);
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
                const auto random_key=optical_key(points[k].cartesian,channel);
                kpm::Fingerprint random;random.add(o.seed);random.append(random_key.data(),sizeof(random_key));
                const auto seed=static_cast<std::int64_t>(random.value()&UINT64_C(0x7fffffffffffffff))|INT64_C(1);
                auto device_key=h_hash;device_key.add(c);device_key.add(a);
                const auto tag=static_cast<std::int64_t>(device_key.value());
                const bool zero=(filter->initial.size()==1 && filter->initial.front()==0) ||
                    (filter->final.size()==1 && filter->final.front()==0);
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
                    pending.push_back({h,p,filter.get(),seed,tag,kind,factor});pending_bytes+=queued_bytes;
                    ++computed;
                    if(pending.size()>=std::size_t(batch_capacity))flush_records();
                    kpm::progress("KPM optics: record queued/computed in optical batch.");
                    continue;
                  }
                }
                // Keep accumulation order when a record takes a different path.
                flush_records();
                if(device_sums.active)kpm_optical_gpu_select(kind,factor);
                moments.resize(cpu_sum?1:config.orders);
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
                  int status=fastcheb?fast_photon_record(*fast_transform,history,directory,h,p,o,*filter,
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
              if(kind==reverse_index && _plot_spontaneous_emission) {
                double norm_squared=0;
                for(const auto& value:p.values)norm_squared+=std::norm(value);
                if(norm_squared>0) {
                  has_emission_operator=true;
                  relative_emission_mass=std::max(relative_emission_mass,std::abs(moments[0])/norm_squared);
                }
              }
              if(writer && stored.find(key)==stored.end())try {
                kpm::timed_cache([&] { writer->append(key,record,moments); });stored.insert(key);
              }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
              auto& target=sums[kind];
              if(!record_reduced && (!device_sums.active || !kpm_optical_gpu_consumed())) {
                kpm::PhaseTimer accumulation(kpm::OpticalHostAdd);(void)accumulation;
                kpm_optical_add(config.orders,factor,moments.data(),target.data());
              }
              kpm::progress(std::string("KPM optics channel ")+(o.isotropic?std::string(1,"xyz"[channel]):"selected")+
                  " ("+weight_name(kind)+")"+(found?": cache hit.":(fastcheb?": photon contraction computed.":": moments computed.")));
            }
          });
        }
        on_root([&]{
          if(k+1<points.size())return;
          flush_records();
          batch_scope.release();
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
          kpm::PhaseTimer reconstruction(kpm::Reconstruction);
          if(fastcheb) {
            if(reconstruct_net && need[reverse_index])
              kpm_optical_add(config.orders,-1,sums[reverse_index].data(),sums[forward_index].data());
            for(int kind=0;kind<3;++kind)if(!densities[kind].empty())
              for(std::size_t j=0;j<sums[kind].size();++j)densities[kind][j]=sums[kind][j]/volume;
            return;
          }
          const double di=(o.valence[1]-o.valence[0])/o.initial_bins,df=(o.conduction[1]-o.conduction[0])/o.final_bins;
          const double normalization=1/(volume*di*df);
          if(reconstruct_net && need[reverse_index])
            kpm_optical_add(config.orders,-1,sums[reverse_index].data(),sums[forward_index].data());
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
  history=OpticalHistory();
  std::vector<double>().swap(moments);
  on_root([&]{
    const double di=(o.valence[1]-o.valence[0])/o.initial_bins,df=(o.conduction[1]-o.conduction[0])/o.final_bins;
    const auto diagnose=[&](const std::vector<double>& data,const std::string& label,bool signed_density=false){
      std::size_t negative=0;double minimum=0,maximum=0,negative_mass=0,absolute_mass=0;
      const auto begin=data.begin()+((fastcheb && !data.empty())?1:0);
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
    summary<<(fastcheb?"KPM FastCheb photon records: computed = ":"KPM optics moment tables: computed = ")<<computed<<", reused = "<<reused
        <<"; approximate Jackson energy width = "<<minimum_resolution<<" to "<<maximum_resolution<<" eV per energy axis.";
    Messages::info(summary.str());
    const auto open=[&](const std::string& name){
      std::ofstream out(directory+"/"+name);if(!out)throw std::runtime_error("Cannot write "+name);
      out.exceptions(std::ios::badbit|std::ios::failbit);out<<std::setprecision(16);
      out<<"# Independent-electron interband KPM; energies in eV; no extra spin degeneracy factor.\n"
         <<"# method: "<<o.method<<(fastcheb?" (experimental finite-frequency extension)":"")<<"\n"
         <<"# num_energy_bins: "<<o.initial_bins<<' '<<o.final_bins<<"\n";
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
        out<<"# carrier_occupation: applied before Jackson broadening, once per transition.\n";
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
        const auto integrals=fastcheb?std::make_pair(net.empty()?0.0:net[std::size_t(i)+1],
            emission_density.empty()?0.0:emission_density[std::size_t(i)+1]):
            photon_integrals(net,_plot_spontaneous_emission?emission_density:empty,o,photon);
        const double emission_integral=integrals.second;
        const double omega=photon*ev_j/hbar;
        const double sigma=pi*ev_j*ev_j*integrals.first/(omega*ev_j);
        const double eps2=sigma/(epsilon0*omega),alpha=sigma/(epsilon0*o.refractive_index*light)*0.01;
        const double prefactor=o.refractive_index*ev_j*ev_j*omega/(epsilon0*hbar*light*light*light)*
            (o.isotropic?1/pi:1/(8*pi*pi));
        const double rate=prefactor*emission_integral*1e-6;
        if(!std::isfinite(sigma) || !std::isfinite(eps2) || !std::isfinite(alpha) || !std::isfinite(rate))
          throw std::runtime_error("Non-finite optical spectrum after occupation integration.");
        if(absorption.is_open())absorption<<photon<<' '<<sigma<<' '<<eps2<<' '<<alpha<<'\n';
        if(gain.is_open())gain<<photon<<' '<<-alpha<<'\n';
        if(emission.is_open())emission<<photon<<' '<<rate<<' '<<rate*photon*ev_j<<'\n';
      }
      if(absorption.is_open())absorption.close();
      if(gain.is_open())gain.close();
      if(emission.is_open())emission.close();
    }
    if(writer)try {
      kpm::timed_cache([&] { writer->checkpoint(true); });
      Messages::info("KPM optics cache saved to "+cache_path);
    }catch(const kpm::CacheIoError& e) {disable_cache(e.what());}
    std::string outputs;
    if(_plot_optical_transitions)outputs+=" kpm_optical_transitions.dat";
    if(_plot_optical_absorption)outputs+=" kpm_optical_absorption.dat";
    if(_plot_spontaneous_emission)outputs+=" kpm_spontaneous_emission.dat";
    if(_plot_optical_gain)outputs+=" kpm_optical_gain.dat";
    Messages::info("KPM optics outputs:"+outputs);
    Messages::info("KPM optics completed in "+std::to_string(std::chrono::duration<double>(
        std::chrono::steady_clock::now()-started).count())+" s.");
  });
}

