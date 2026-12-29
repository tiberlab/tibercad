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
 * \file KpmMpiTasks.h
 * \brief MPI scheduling of independent numerical tasks.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_MPI_TASKS_H
#define TC_KPM_MPI_TASKS_H

#include "KpmTaskWorker.h"
#include "libmesh/parallel.h"
#include "libmesh/point.h"
#include "KpmParallelMoments.h"
#include <mpi.h>
#include <chrono>
#include <functional>
#include <memory>
#include <numeric>
#include <sstream>
#include <thread>
#ifdef _OPENMP
#include <omp.h>
#endif
extern "C" int kpm_set_worker_device(int);

// Only prepared numerical data crosses this boundary. Providers, communicators,
// caches and reconstruction objects are never used by a compute thread.
namespace kpm {
struct MpiPacket {
  std::vector<int> integers;
  std::vector<std::int64_t> seeds;
  std::vector<double> reals;
  std::vector<libMesh::Complex> values;
  double seconds=0;
};
class MpiTasks {
 public:
  using Execute=std::function<MpiPacket(MpiPacket&)>;
  using Consume=std::function<void(MpiPacket&&)>;
  static bool eligible(const libMesh::Parallel::Communicator& comm,const std::vector<int>& ranks) {
    int support=MPI_THREAD_SINGLE,main=0;
    const bool queried=MPI_Query_thread(&support)==MPI_SUCCESS && MPI_Is_thread_main(&main)==MPI_SUCCESS;
    int ok=queried && comm.size()>1 && ranks.size()>1 && main && support>=MPI_THREAD_FUNNELED;
#ifdef _OPENMP
    if(omp_in_parallel())ok=0;
#endif
    comm.min(ok);return ok!=0;
  }
  MpiTasks(const libMesh::Parallel::Communicator& comm,const std::vector<int>& ranks,
      bool gpu,int ordinal,Execute execute,std::function<void()> finalize={}):_ranks(ranks),_execute(std::move(execute)),
      _busy(comm.size(),false),_consume(comm.size()),_counts(comm.size(),0) {
    _comm.duplicate(comm);
    char host[MPI_MAX_PROCESSOR_NAME];int length=0;MPI_Get_processor_name(host,&length);
    const std::string name(host,length);std::vector<std::string> hosts;
    _comm.allgather(name,hosts);
    for(auto rank:_ranks)if(hosts[rank]==name)++_local_workers;
#ifdef _OPENMP
    _producer_threads=std::max(1,omp_get_max_threads());
#endif
    moment_collective_guard(_comm,[&]{
      if(std::find(_ranks.begin(),_ranks.end(),int(_comm.rank()))!=_ranks.end()) {
        const int threads=std::max(1,_producer_threads-1);
        _worker=std::make_unique<TaskWorker>([gpu,ordinal,threads]{
#ifdef _OPENMP
          omp_set_num_threads(threads);
#else
          (void)threads;
#endif
          if(gpu && kpm_set_worker_device(ordinal))
            throw std::runtime_error("Cannot activate MPI task GPU");
        },[finalize]{if(finalize)finalize();kpm_profile_finish();});
        _worker->submit([]{return 0;}).get(); // Collective startup failure.
      }
    });
#ifdef _OPENMP
    omp_set_num_threads(1); // Reserve the calling thread for provider and MPI.
#endif
    _began=std::chrono::steady_clock::now();
  }
  ~MpiTasks() {
    // No collectives in destruction, including during exception unwinding.
    _worker.reset();
#ifdef _OPENMP
    omp_set_num_threads(_producer_threads);
#endif
  }
  // All ranks enter this service region. Root may issue zero or more queue
  // commands inside operation; other main threads service them until Stop.
  template<class Operation> void root_operation(const Operation& operation) {
    std::string failure;
    if(_comm.rank()==0) {
      try {operation();}catch(const std::exception& e){failure=e.what();}
      catch(...){failure="Unknown MPI task producer failure";}
      int stop=0;_comm.broadcast(stop);
    }else {
      for(;;) {
        int command=0;_comm.broadcast(command);if(!command)break;
        try {perform(command);}
        catch(const std::exception& e){if(failure.empty())failure=e.what();}
        catch(...){if(failure.empty())failure="Unknown MPI task service failure";}
      }
    }
    // A service error normally propagates through the collective guard; retain
    // a non-root failure as well rather than silently losing it.
    int origin=failure.empty()?int(_comm.size()):int(_comm.rank());_comm.min(origin);
    if(origin<int(_comm.size())) {
      _comm.broadcast(failure,origin);throw std::runtime_error(failure);
    }
  }
  // Root only, inside root_operation. At most one numerical job per rank and
  // one bounded transfer are resident; scheduling follows actual completion.
  void submit(MpiPacket input,Consume consume) {
    PhaseTimer wall(MpiWall);
    poll(false);
    int target=idle();
    while(target<0){poll(true);target=idle();}
    _target=target;_wire=std::move(input);_consume[target]=std::move(consume);
    int command=1;_comm.broadcast(command);perform(command);
    _next=(std::find(_ranks.begin(),_ranks.end(),target)-_ranks.begin()+1)%_ranks.size();
  }
  void finish() {
    PhaseTimer wall(MpiWall);
    while(std::any_of(_busy.begin(),_busy.end(),[](bool b){return b;}))poll(true);
    int command=3;_comm.broadcast(command);perform(command);
  }
  std::size_t local_workers()const{return _local_workers;}
  std::string summary()const {
    std::ostringstream s;s<<"MPI independent tasks: workers="<<_ranks.size()
        <<"; completed="<<std::accumulate(_counts.begin(),_counts.end(),std::size_t(0))
        <<"; transferred MiB="<<_bytes/1048576.0<<"; numeric sum_s="<<_numeric
        <<"; wall_s="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-_began).count()
        <<"; tasks/rank=";
    for(auto r:_ranks)s<<r<<':'<<_counts[r]<<' ';
    return s.str();
  }
 private:
  int idle()const {
    for(std::size_t i=0;i<_ranks.size();++i) {
      const auto rank=_ranks[(i+_next)%_ranks.size()];if(!_busy[rank])return rank;
    }
    return -1;
  }
  void poll(bool wait) {
    _wait=wait;int command=2;_comm.broadcast(command);perform(command);
  }
  template<class T> void route(std::vector<T>& values,int source,int destination) {
    PhaseTimer transfer(MpiCommunication);
    std::uint64_t size=_comm.rank()==unsigned(source)?values.size():0;
    _comm.broadcast(size,source);
    moment_collective_guard(_comm,[&]{
      if(_comm.rank()==unsigned(destination)) {
        if(size>values.max_size())throw std::length_error("MPI task buffer exceeds address range");
        values.resize(static_cast<std::size_t>(size));
      }
    });
    if(source==destination)return;
    // Keep individual MPI messages below the count limit and bound staging RAM.
    constexpr std::size_t chunk_size=1u<<18;
    std::vector<T> chunk;
    moment_collective_guard(_comm,[&]{
      if(_comm.rank()==unsigned(source) || _comm.rank()==unsigned(destination))
        chunk.reserve(static_cast<std::size_t>(std::min<std::uint64_t>(size,chunk_size)));
    });
    for(std::uint64_t first=0;first<size;first+=chunk_size) {
      const auto count=static_cast<std::size_t>(std::min<std::uint64_t>(chunk_size,size-first));
      if(_comm.rank()==unsigned(source)) {
        chunk.assign(values.begin()+first,values.begin()+first+count);
        _comm.send(destination,chunk);
      }else if(_comm.rank()==unsigned(destination)) {
        chunk.resize(count);_comm.receive(source,chunk);
        std::copy(chunk.begin(),chunk.end(),values.begin()+first);
      }
    }
    if(_comm.rank()==0)_bytes+=double(size)*sizeof(T);
  }
  void route_packet(int source,int destination) {
    route(_wire.integers,source,destination);route(_wire.seeds,source,destination);
    route(_wire.reals,source,destination);route(_wire.values,source,destination);
    _comm.broadcast(_wire.seconds,source);
  }
  void perform(int command) {
    if(command==3) {
#ifdef _OPENMP
      omp_set_num_threads(_producer_threads); // No workers remain: reconstruct with the full team.
#endif
      return;
    }
    if(command==1) {
#ifdef _OPENMP
      omp_set_num_threads(1);
#endif
      _comm.broadcast(_target);
      route_packet(0,_target);
      moment_collective_guard(_comm,[&]{
        if(_comm.rank()==unsigned(_target)) {
          if(!_worker || _future.valid())throw std::logic_error("MPI task rank is not idle");
          _input=std::move(_wire);
          _future=_worker->submit([this]{
            const auto start=std::chrono::steady_clock::now();
            _output=_execute(_input);
            if(!std::all_of(_output.reals.begin(),_output.reals.end(),[](double v){return std::isfinite(v);}))
              throw std::runtime_error("Non-finite MPI numerical task result");
            _output.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            return 0;
          });
        }
      });
      _wire={};_busy[_target]=true;
      if(_comm.rank()==0){kpm_profile_count(MpiCalls,1);kpm_profile_max(MpiWorkers,std::count(_busy.begin(),_busy.end(),true));}
      return;
    }
    if(command!=2)throw std::logic_error("Unknown MPI task command");
    _comm.broadcast(_wait);
    std::vector<int> ready;
    unsigned delay=100;
    do {
      int status=_future.valid() && _future.wait_for(std::chrono::microseconds(0))==std::future_status::ready;
      _comm.allgather(status,ready);
      if(!_wait || std::any_of(ready.begin(),ready.end(),[](int r){return r!=0;}))break;
      std::this_thread::sleep_for(std::chrono::microseconds(delay));
      delay=std::min(10000u,2*delay);
    }while(true);
    for(unsigned rank=0;rank<ready.size();++rank)if(ready[rank]) {
      moment_collective_guard(_comm,[&]{
        if(_comm.rank()==rank){_future.get();_input={};_wire=std::move(_output);}
      });
      route_packet(rank,0);
      _busy[rank]=false;
      moment_collective_guard(_comm,[&]{
        if(_comm.rank()==0) {
          ++_counts[rank];_numeric+=_wire.seconds;
          auto consume=std::move(_consume[rank]);consume(std::move(_wire));
        }
      });
      _wire={};
    }
  }
  libMesh::Parallel::Communicator _comm;
  std::vector<int> _ranks;
  Execute _execute;
  std::unique_ptr<TaskWorker> _worker;
  MpiPacket _wire,_input,_output;
  std::future<int> _future;
  std::vector<bool> _busy;
  std::vector<Consume> _consume;
  std::vector<std::size_t> _counts;
  int _target=0,_producer_threads=1;
  bool _wait=false;
  std::size_t _next=0,_local_workers=0;
  double _bytes=0,_numeric=0;
  std::chrono::steady_clock::time_point _began;
};
// Prepared scalar K task. Random seeds and projector geometry do not depend
// on the destination rank or the order in which jobs finish.
inline MpiPacket run_scalar_mpi_task(MpiPacket& packet) {
  auto& args=packet.integers;
  if(args.size()<13 || packet.seeds.empty() || packet.reals.size()<2)
    throw std::runtime_error("Incomplete scalar MPI task");
  const int n=args[0],M=args[1],R=args[2],P=args[3],groups=args[4],orbs=args[5],
      gpu=args[6],cpu=args[7],lanczos=args[8],period=args[9],block=args[10],cap=args[11],nnz=args[12];
  if(n<1 || M<2 || R<1 || P<1 || nnz<0 || cap<1 || orbs<1 || n%orbs ||
      packet.values.size()!=std::size_t(nnz) || packet.seeds.size()!=std::size_t(P)+1 ||
      std::size_t(P)>(std::numeric_limits<std::size_t>::max()-2)/M)
    throw std::runtime_error("Invalid scalar MPI task shape");
  std::size_t cursor=13;
  const auto take=[&](std::size_t count) {
    if(count>args.size()-cursor)throw std::runtime_error("Truncated scalar MPI indices");
    std::vector<int> out(args.begin()+cursor,args.begin()+cursor+count);cursor+=count;return out;
  };
  const auto raw_rows=take(std::size_t(n)+1),raw_cols=take(nnz);
  auto group=take(groups?n:0),color=take(period>1?n:0),reverse=take(P);
  const auto atoms=groups?std::size_t(n/orbs):0;
  if(cursor!=args.size() || packet.reals.size()!=2+3*atoms+3*std::size_t(P))
    throw std::runtime_error("Invalid scalar MPI projector geometry");
  MpiPacket result;result.reals.resize(2+std::size_t(M)*P);
  int dummy=0;libMesh::Complex unused{};
  std::vector<libMesh::Complex> phase;
  std::vector<double> moments;
  for(int attempt=0;attempt<2;++attempt) {
    auto rows=raw_rows,cols=raw_cols;auto values=packet.values;
    struct Release {~Release(){kpm_release_operator();}} release;
    double common_center=0,common_width=0;
    bool retry=false;
    for(int first=0;first<P;first+=cap) {
      const int count=std::min(cap,P-first);
      phase.resize(atoms*count);moments.resize(std::size_t(M)*count);
      if(groups) {
        const double amplitude=1/std::sqrt(packet.reals[1]);
#pragma omp parallel for schedule(static) if(phase.size()>=32768)
        for(std::size_t index=0;index<phase.size();++index) {
          const auto atom=index%atoms,projection=first+index/atoms;
          const libMesh::Point position(packet.reals[2+3*atom],packet.reals[3+3*atom],packet.reals[4+3*atom]);
          const auto offset=2+3*atoms+3*projection;
          const libMesh::Point point(packet.reals[offset],packet.reals[offset+1],packet.reals[offset+2]);
          phase[index]=std::polar(amplitude,(reverse[projection]?-0.1:0.1)*(point*position));
        }
      }
      double center=0,width=0;std::array<char,512> error{};
      kpm_profile_scalar(n,nnz,R*count,M);
      const int status=kpm_compute_moments(n,nnz,rows.data(),nnz?cols.data():&dummy,
          nnz?values.data():&unused,M,R,count,packet.seeds.data()+1+first,packet.seeds[0],
          &center,&width,moments.data(),gpu,cpu,error.data(),error.size(),groups,
          groups?group.data():&dummy,groups?phase.data():&unused,orbs,packet.reals[0],
          attempt?0:lanczos,period,period>1?color.data():&dummy,block,first?2:1,1,0,0);
      if(status) {
        if(status==3 && !attempt){retry=true;break;}
        throw std::runtime_error(error[0]?error.data():"Scalar MPI recurrence failed");
      }
      if(!first){common_center=center;common_width=width;}
      else if(center!=common_center || width!=common_width){retry=true;break;}
      std::copy(moments.begin(),moments.end(),result.reals.begin()+2+std::size_t(first)*M);
    }
    if(!retry) {
      result.reals[0]=common_center;result.reals[1]=common_width;return result;
    }
  }
  throw std::runtime_error("Scalar MPI K scale changed after enclosing-bounds retry");
}
}
#endif
