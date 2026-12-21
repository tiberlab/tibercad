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
 * \file KpmParallelMoments.h
 * \brief Scalar moment interfaces and MPI distribution.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_PARALLEL_MOMENTS_H
#define TC_KPM_PARALLEL_MOMENTS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include "KpmTiming.h"

// The C ABI is shared by the module and its independent numerical core.
extern "C" int kpm_compute_moments(int, int, int*, int*, libMesh::Complex*,
    int, int, int, const std::int64_t*, std::int64_t, double*, double*, double*,
    int, int, char*, int, int, const int*, const libMesh::Complex*, int, double,
    int, int, const int*, int, int, int, double, double);
extern "C" void kpm_release_operator();

namespace kpm {
// Root owns the raw operator and the output; worker ranks receive one batch.
// MPI runs only on the main thread. Each process owns independent core state.
struct MomentInput {
  int n=0, orders=0, probes=0, projections=0, groups=0, orbitals=1;
  int cuda=0, cpu=0, lanczos=0, period=1, block=1;
  std::int64_t bounds_seed=1;
  double trace=0;
  const std::vector<int>* rows=nullptr;
  const std::vector<int>* columns=nullptr;
  const std::vector<libMesh::Complex>* values=nullptr;
  const std::vector<int>* group=nullptr;
  const std::vector<int>* color=nullptr;
  const std::vector<libMesh::Complex>* phase=nullptr;
  const std::vector<std::int64_t>* seeds=nullptr;
};

// One K owns these buffers across projector batches; never infer identity from
// dimensions or sparsity. The caller creates a new state at the next K.
struct MpiMomentState {
  bool ready=false, core_ready=false;
  double center=0, width=0, safe_center=0, safe_width=0;
  std::vector<int> rows,cols,group,color;
  std::vector<libMesh::Complex> values;
  ~MpiMomentState(){kpm_release_operator();}
};

// Jump the existing xorshift stream by powers of its GF(2) linear map.
// Splitting whole Hadamard cycles also preserves the existing color sequence.
inline std::uint64_t jump_probe_state(std::uint64_t state, std::uint64_t steps) {
  std::array<std::uint64_t,64> map, square;
  const auto next=[](std::uint64_t x){x^=x<<13;x^=x>>7;return x^(x<<17);};
  const auto apply=[](const std::array<std::uint64_t,64>& a,std::uint64_t x){
    std::uint64_t out=0;
    for(int b=0;b<64;++b)if((x>>b)&1)out^=a[b];
    return out;
  };
  for(int b=0;b<64;++b)map[b]=next(std::uint64_t(1)<<b);
  while(steps) {
    if(steps&1)state=apply(map,state);
    steps>>=1;if(!steps)break;
    for(int b=0;b<64;++b)square[b]=apply(map,map[b]);
    map=square;
  }
  return state;
}

template<class Comm,class Operation>
void moment_collective_guard(const Comm& comm,Operation operation) {
  std::string failure;
  try {operation();}catch(const std::exception& e){failure=e.what();}
  catch(...){failure="Unknown MPI moment worker failure.";}
  int origin=failure.empty()?static_cast<int>(comm.size()):static_cast<int>(comm.rank());
  comm.min(origin);
  if(origin<static_cast<int>(comm.size())) {
    comm.broadcast(failure,origin);
    throw std::runtime_error("KPM MPI rank "+std::to_string(origin)+": "+failure);
  }
}

template<class Comm,class T>
void moment_broadcast(const Comm& comm,std::vector<T>& data) {
  PhaseTimer transfer(MpiCommunication);
  std::uint64_t size=data.size();comm.broadcast(size);
  moment_collective_guard(comm,[&]{
    if(size>data.max_size())throw std::length_error("MPI moment buffer is too large.");
    data.resize(static_cast<std::size_t>(size));
  });
  comm.broadcast(data);
}

// Replicate H, distribute independent reference-k projectors first, otherwise
// complete probe/color cycles. This is task parallelism, not domain decomposition:
// each active worker must be able to hold H and its bounded recurrence workspace.
template<class Comm>
void mpi_moments(const Comm& comm,const std::vector<int>& ranks,const MomentInput& in,
    MpiMomentState& state,double* output,double& center,double& width) {
  PhaseTimer wall(MpiWall);
  kpm_profile_count(MpiCalls,1);
  const bool root=comm.rank()==0;
  std::vector<int> args;
  moment_collective_guard(comm,[&]{
    if(root)args={in.n,in.orders,in.probes,in.projections,in.groups,in.orbitals,
        in.cuda,in.cpu,in.lanczos,in.period,in.block};
  });
  moment_broadcast(comm,args);
  const int n=args[0],M=args[1],R=args[2],P=args[3],groups=args[4],orbs=args[5];
  const int gpu=args[6],cpu=args[7],lanczos=args[8],period=args[9],block=args[10];
  std::int64_t bounds_seed=in.bounds_seed;comm.broadcast(bounds_seed);
  double trace=in.trace;comm.broadcast(trace);
  double safe_center=state.safe_center,safe_width=state.safe_width;
  if(state.ready){center=state.center;width=state.width;}
  // Compute one deterministic scale, shared by every worker. Pilot arrays die
  // before worker replicas are allocated. The pilot performs bounds only.
  moment_collective_guard(comm,[&]{
    if(!root||state.ready)return;
    std::vector<double> diagonal(n,0),radius(n,0);
    bool lower=false,upper=false;
    for(int row=0;row<n;++row)
      for(int e=(*in.rows)[row]-1;e<(*in.rows)[row+1]-1;++e) {
        lower=lower||(*in.columns)[e]-1<row;upper=upper||(*in.columns)[e]-1>row;
      }
    for(int row=0;row<n;++row)
      for(int e=(*in.rows)[row]-1;e<(*in.rows)[row+1]-1;++e) {
        const int col=(*in.columns)[e]-1;
        if(col==row)diagonal[row]+=(*in.values)[e].real();
        else {
          radius[row]+=std::abs((*in.values)[e]);
          if(lower!=upper)radius[col]+=std::abs((*in.values)[e]);
        }
      }
    double lo=std::numeric_limits<double>::infinity(),hi=-lo;
    for(int row=0;row<n;++row) {
      lo=std::min(lo,diagonal[row]-radius[row]);hi=std::max(hi,diagonal[row]+radius[row]);
    }
    safe_center=0.5*lo+0.5*hi;
    const double span=0.5*hi-0.5*lo;
    double padding=std::max(0.01*span,64*std::numeric_limits<double>::epsilon()*
        std::max({1.0,std::abs(lo),std::abs(hi)}));
    if(span==0)padding=std::max(padding,1e-6);
    safe_width=span+padding;center=safe_center;width=safe_width;
    if(lanczos>0) {
      auto rows=*in.rows,cols=*in.columns;auto values=*in.values;
      const auto nnz=static_cast<std::size_t>(rows.back()-1);cols.resize(nnz);values.resize(nnz);
      int dummy=0;libMesh::Complex unused{};double ignored[2]{};
      std::array<char,256> error{};
      const int status=kpm_compute_moments(n,cols.size(),rows.data(),cols.data(),values.data(),
          2,1,1,&bounds_seed,bounds_seed,&center,&width,ignored,gpu,cpu,error.data(),error.size(),
          0,&dummy,&unused,n,n,lanczos,1,&dummy,1,3,1,0,0);
      kpm_release_operator();
      if(status)throw std::runtime_error(error[0]?error.data():"Cannot estimate common MPI energy bounds.");
    }
  });
  comm.broadcast(center);comm.broadcast(width);comm.broadcast(safe_center);comm.broadcast(safe_width);

  auto& rows=state.rows;auto& cols=state.cols;auto& group=state.group;auto& color=state.color;
  auto& values=state.values;
  std::vector<libMesh::Complex> phase;
  std::vector<std::int64_t> seeds;
  moment_collective_guard(comm,[&]{
    if(root) {
      if(!state.ready) {
        rows=*in.rows;
        const auto nnz=static_cast<std::size_t>(rows.back()-1);
        cols.assign(in.columns->begin(),in.columns->begin()+nnz);
        values.assign(in.values->begin(),in.values->begin()+nnz);
        if(groups>0)group=*in.group;
        if(period>1)color=*in.color;
      }
      seeds=*in.seeds;if(groups>0)phase=*in.phase;
    }
  });
  if(!state.ready) {
    moment_broadcast(comm,rows);moment_broadcast(comm,cols);moment_broadcast(comm,values);
    moment_broadcast(comm,group);moment_broadcast(comm,color);
  }
  moment_broadcast(comm,seeds);moment_broadcast(comm,phase);

  const auto found=std::find(ranks.begin(),ranks.end(),static_cast<int>(comm.rank()));
  const int worker=found==ranks.end()?-1:static_cast<int>(found-ranks.begin());
  const int cycles=R/period;
  int projector_groups=1,probe_groups=1,active=0;
  // A rectangular projector/probe decomposition uses spare ranks even when
  // only a few reference k points share K. Prefer projector parallelism on ties.
  for(int p=1;p<=std::min<int>(P,ranks.size());++p) {
    const int r=std::min<int>(cycles,ranks.size()/p);
    if(p*r>=active){projector_groups=p;probe_groups=r;active=p*r;}
  }
  kpm_profile_max(MpiWorkers,active);
  const auto first_part=[](int part,int units,int parts){
    return part*(units/parts)+std::min(part,units%parts);
  };
  const auto part_count=[](int part,int units,int parts){return units/parts+(part<units%parts);};
  const auto first_projector=[&](int w){return first_part(w%projector_groups,P,projector_groups);};
  const auto count_projectors=[&](int w){return part_count(w%projector_groups,P,projector_groups);};
  const auto first_cycle=[&](int w){return first_part(w/projector_groups,cycles,probe_groups);};
  const auto count_cycles=[&](int w){return part_count(w/projector_groups,cycles,probe_groups);};
  const bool working=worker>=0&&worker<active;
  const int localP=working?count_projectors(worker):0;
  const int localR=working?count_cycles(worker)*period:0;
  std::vector<std::int64_t> local_seeds;
  std::vector<double> moments,piece;
  std::vector<libMesh::Complex> local_phase;
  moment_collective_guard(comm,[&]{
    if(active==0)throw std::runtime_error("No complete probe cycle available for MPI.");
    if(working) {
      const int firstP=first_projector(worker);
      local_seeds.assign(seeds.begin()+firstP,seeds.begin()+firstP+localP);
      if(first_cycle(worker)>0) {
        const auto steps=static_cast<std::uint64_t>(first_cycle(worker))*
            static_cast<std::uint64_t>(groups>0?groups:n);
        for(auto& seed:local_seeds) {
          std::uint64_t state;std::memcpy(&state,&seed,sizeof(state));
          state=jump_probe_state(state,steps);std::memcpy(&seed,&state,sizeof(state));
        }
      }
      if(groups>0) {
        const auto atoms=static_cast<std::size_t>(n/orbs);
        local_phase.assign(phase.begin()+atoms*firstP,phase.begin()+atoms*(firstP+localP));
      }
      moments.resize(static_cast<std::size_t>(M)*localP);
    }
    piece.reserve(static_cast<std::size_t>(M)*(1+(P-1)/projector_groups));
  });
  // Release the broadcast phase table after taking the local projector slice.
  std::vector<libMesh::Complex>().swap(phase);
  int dummy=0;libMesh::Complex unused{};
  for(int attempt=0;attempt<2;++attempt) {
    int status=0;std::array<char,256> error{};
    PhaseTimer numeric(MpiCompute);
    moment_collective_guard(comm,[&]{
      if(working)status=kpm_compute_moments(n,cols.size(),rows.data(),
          cols.empty()?&dummy:cols.data(),values.empty()?&unused:values.data(),
          M,localR,localP,local_seeds.data(),bounds_seed,&center,&width,moments.data(),
          gpu,cpu,error.data(),error.size(),groups,group.empty()?&dummy:group.data(),
          local_phase.empty()?&unused:local_phase.data(),orbs,trace,lanczos,period,
          color.empty()?&dummy:color.data(),block,state.core_ready?2:1,1,center,width);
    });
    int worst=status;comm.max(worst);
    numeric.stop();
    if(worst==0)break;
    if(worst!=3||attempt==1) {
      moment_collective_guard(comm,[&]{
        if(status)throw std::runtime_error(error[0]?error.data():"Moment expansion failed (status "+std::to_string(status)+").");
      });
    }
    // A missed outlier on any worker invalidates that scale on every worker.
    // Re-export raw values from root; never mix moments on different intervals.
    kpm_profile_count(MpiBoundRetries,1);
    center=safe_center;width=safe_width;state.core_ready=false;
    moment_collective_guard(comm,[&]{if(root){
      rows=*in.rows;const auto nnz=static_cast<std::size_t>(rows.back()-1);
      cols.assign(in.columns->begin(),in.columns->begin()+nnz);
      values.assign(in.values->begin(),in.values->begin()+nnz);
    }});
    moment_broadcast(comm,rows);moment_broadcast(comm,cols);moment_broadcast(comm,values);
  }
  state.ready=true;state.core_ready=working;
  state.center=center;state.width=width;state.safe_center=safe_center;state.safe_width=safe_width;
  if(root)std::fill(output,output+static_cast<std::size_t>(M)*P,0.0);
  for(int w=0;w<active;++w) {
    const int firstP=first_projector(w);
    const int countP=count_projectors(w);
    moment_collective_guard(comm,[&]{
      piece.resize(static_cast<std::size_t>(M)*countP);
      if(static_cast<int>(comm.rank())==ranks[w])std::copy(moments.begin(),moments.end(),piece.begin());
    });
    { PhaseTimer transfer(MpiCommunication);comm.broadcast(piece,ranks[w]); }
    if(root) {
      const double weight=static_cast<double>(count_cycles(w)*period)/R;
      for(std::size_t m=0;m<piece.size();++m)output[static_cast<std::size_t>(M)*firstP+m]+=weight*piece[m];
    }
  }
  if(root)for(int p=0;p<P;++p)output[static_cast<std::size_t>(p)*M]=trace;
}
}
#endif
