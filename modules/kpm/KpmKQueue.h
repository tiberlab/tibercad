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
 * \file KpmKQueue.h
 * \brief Bounded scheduling of independent GPU K tasks.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_K_QUEUE_H
#define TC_KPM_K_QUEUE_H
#include "KpmTaskWorker.h"
#include "KpmSnapshot.h"
#include "KpmTiming.h"
#include "KpmMemory.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <cmath>
#include <deque>
#include <exception>
#include <functional>
#include <future>
#include <iomanip>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace kpm {
struct KTaskTimes {double recurrence=0,reduction=0,selection=0,upload=0,download=0;};
// One serial producer owns provider/Fortran/MPI/cache operations. Persistent
// compute-only workers own CUDA contexts. A separate dispatcher keeps GPUs
// supplied while the serial producer is busy assembling the next Hamiltonian.
class KQueue {
  struct Task {
    std::size_t id=0,bytes=0;double work=0;
    std::function<KTaskTimes(bool)> run;
  };
  struct Slot {
    int device=0;bool enabled=false,usable=false,bounded=false;
    std::unique_ptr<TaskWorker> worker;
    std::future<int> future;
    Task task;KTaskTimes measured;
    std::array<double,81> cost{};
    double correction=1,overhead=0,start=0,end=0,expected=0,last=0,wall=0;
    std::size_t jobs=0;KTaskTimes totals;
    double estimate(double work) const {
      const auto chunks=std::floor(work/80);
      const int tail=std::max(0,std::min(80,static_cast<int>(std::ceil(work-chunks*80))));
      return std::max(1e-8,(chunks*cost[80]+cost[tail])*correction+overhead);
    }
  };
 public:
  KQueue(int visible,int cap,double future_work):_cap(cap?std::min(cap,visible):visible),_future(future_work) {
    const double headroom=host_memory_headroom();
    _budget=static_cast<std::size_t>(std::min(1024.0*1024*1024,
        std::isfinite(headroom)?std::max(1.0,headroom*0.25):256.0*1024*1024));
    int threads=1;
#ifdef _OPENMP
    threads=std::max(1,omp_get_max_threads()/std::max(1,_cap));
#endif
    for(int device=0;device<visible;++device) {
      std::unique_ptr<Slot> slot(new Slot);slot->device=device;
      slot->worker.reset(new TaskWorker([device,threads] {
        if(kpm_set_worker_device(device))throw std::runtime_error("Cannot activate K-queue GPU");
#ifdef _OPENMP
        omp_set_num_threads(threads);
#else
        (void)threads;
#endif
      },[]{kpm_profile_finish();}));
      _slots.push_back(std::move(slot));
    }
  }
  ~KQueue() {
    {std::lock_guard<std::mutex> lock(_mutex);(void)lock;_stop=true;}
    _changed.notify_all();if(_dispatcher.joinable())_dispatcher.join();
    // All captures (including caller-owned output references) stay alive until
    // callbacks stop, also when producer assembly/cache preparation throws.
    for(auto& slot:_slots)if(slot->future.valid())slot->future.wait();
    for(auto& slot:_slots)slot->worker.reset();
  }
  void reserve(std::size_t bytes) {
    const double start=kpm_wall_seconds();
    std::unique_lock<std::mutex> lock(_mutex);
    _changed.wait(lock,[&] {return _fatal || !_resident ||
        (_resident<=_budget && bytes<=_budget-_resident &&
         _inflight<2*static_cast<std::size_t>(_cap));});
    if(_fatal)std::rethrow_exception(_fatal);
    _producer_wait+=kpm_wall_seconds()-start;
  }
  void initialize(void* snapshot,int n,int nnz,int orders) {
    if(_initialized)return;
    const auto start=kpm_wall_seconds();
    struct Drain {
      std::vector<std::unique_ptr<Slot>>& slots;
      ~Drain(){for(auto& slot:slots)if(slot->future.valid())slot->future.wait();}
    } drain{_slots};
    (void)drain; // Lifetime guard: finish submitted work on every exit.
    for(auto& owner:_slots) {
      Slot* slot=owner.get();
      slot->future=slot->worker->submit([slot,snapshot,orders] {
        std::array<char,256> error{};
        slot->enabled=kpm_k_calibrate(snapshot,orders,slot->cost.data(),error.data(),error.size())==0;
        slot->usable=slot->enabled;
        if(!slot->enabled) {
          std::string log="KPM multi-GPU K queue calibration failed: device="+
              std::to_string(slot->device)+" reason="+error.data();
          kpm_profile_scalar_note(log.c_str());
        }
        return 0;
      });
    }
    for(auto& slot:_slots)try{slot->future.get();}catch(...){slot->enabled=false;slot->usable=false;}
    std::vector<Slot*> ranked;
    for(auto& slot:_slots)if(slot->enabled)ranked.push_back(slot.get());
    std::sort(ranked.begin(),ranked.end(),[](Slot* a,Slot* b){return a->estimate(80)<b->estimate(80);});
    if(ranked.empty())throw std::runtime_error("No usable GPU for K queue");
    for(std::size_t i=_cap;i<ranked.size();++i)ranked[i]->enabled=false;
    const double best=ranked.front()->estimate(80);
    for(auto& slot:_slots)slot->bounded=slot->estimate(80)>2*best;
    _scale=static_cast<double>(n)+nnz;_orders=orders;_initialized=true;
    std::ostringstream log;log<<"KPM multi-GPU K queue: visible="<<_slots.size()
        <<" cap="<<_cap<<" host_budget_MiB="<<_budget/1048576.0
        <<" calibration_wall_s="<<kpm_wall_seconds()-start
        <<"; whole-K tasks, serial preparation, full H per worker";
    note(log);
    _dispatcher=std::thread([this] {
      std::unique_lock<std::mutex> lock(_mutex);
      while(!_stop) {
        try {step();}
        catch(...) {_fatal=std::current_exception();_stop=true;}
        _changed.notify_all();
        if(!_stop)_changed.wait_for(lock,std::chrono::milliseconds(1));
      }
    });
  }
  double weight(int n,int nnz,int orders,int rhs) const {
    return rhs*((static_cast<double>(n)+nnz)/_scale)*(static_cast<double>(orders)/_orders);
  }
  void submit(std::size_t id,std::size_t bytes,double work,double nominal,
      std::function<KTaskTimes(bool)> run) {
    std::lock_guard<std::mutex> lock(_mutex);(void)lock;
    if(_fatal)std::rethrow_exception(_fatal);
    _pending.push_back({id,bytes,work,std::move(run)});
    _resident+=bytes;++_inflight;_peak=std::max(_peak,_resident);
    _future=std::max(0.0,_future-nominal);_changed.notify_all();
  }
  void serial_barrier(double nominal) {
    std::unique_lock<std::mutex> lock(_mutex);
    _future=std::max(0.0,_future-nominal);_changed.notify_all();
    _changed.wait(lock,[&]{return _fatal || !_inflight;});
    if(_fatal)std::rethrow_exception(_fatal);
  }
  void finish() {
    {
      std::unique_lock<std::mutex> lock(_mutex);
      _future=0;_changed.notify_all();
      _changed.wait(lock,[&]{return _fatal || !_inflight;});
      if(_fatal)std::rethrow_exception(_fatal);
      _stop=true;_changed.notify_all();
    }
    if(_dispatcher.joinable())_dispatcher.join();
    if(!_initialized)return;
    const auto end=kpm_wall_seconds();
    int used=0;double total=0;
    for(auto& slot:_slots) {
      if(slot->jobs){++used;total+=slot->wall;}
      std::ostringstream log;log<<std::fixed<<std::setprecision(6)
          <<"KPM multi-GPU K worker: device="<<slot->device<<" completed_K="<<slot->jobs
          <<" task_wall_s="<<slot->wall<<" recurrence_s="<<slot->totals.recurrence
          <<" reduction_s="<<slot->totals.reduction<<" selection_s="<<slot->totals.selection
          <<" H2D_s="<<slot->totals.upload<<" D2H_s="<<slot->totals.download
          <<" final_idle_s="<<(slot->jobs?end-slot->last:end-_began)
          <<" bounded_CSR="<<slot->bounded;
      note(log);
    }
    std::ostringstream log;log<<"KPM multi-GPU K queue summary: used_devices="<<used
        <<" peak_concurrent="<<_peak_active<<" completed_K="<<_completed<<" retries="<<_retries<<" wall_s="<<end-_began
        <<" sum_task_s="<<total<<" producer_backpressure_s="<<_producer_wait
        <<" peak_host_task_MiB="<<_peak/1048576.0;
    note(log);kpm_profile_max(MaxGpuDevices,std::max<std::size_t>(1,_peak_active));
    kpm_profile_add(GpuKQueueWall,end-_began);
  }
 private:
  static void note(const std::ostringstream& log){kpm_profile_scalar_note(log.str().c_str());}
  void step() {
    for(auto& owner:_slots) {
      auto& slot=*owner;
      if(!slot.future.valid() || slot.future.wait_for(std::chrono::milliseconds(0))!=std::future_status::ready)continue;
      try {
        slot.future.get();
        const double wall=slot.end-slot.start;
        const double actual=slot.measured.recurrence+slot.measured.reduction;
        const double predicted=std::max(1e-8,slot.estimate(slot.task.work)-slot.overhead);
        if(actual>0)slot.correction*=0.5+0.5*std::max(0.25,std::min(4.0,actual/predicted));
        slot.overhead=0.5*slot.overhead+0.5*std::max(0.0,wall-actual-slot.measured.selection);
        ++slot.jobs;slot.wall+=wall;slot.last=slot.end;
        slot.totals.recurrence+=slot.measured.recurrence;slot.totals.reduction+=slot.measured.reduction;
        slot.totals.selection+=slot.measured.selection;slot.totals.upload+=slot.measured.upload;
        slot.totals.download+=slot.measured.download;
        std::ostringstream log;log<<"KPM multi-GPU K completed: K="<<slot.task.id<<" device="<<slot.device
            <<" work="<<slot.task.work<<" task_wall_s="<<wall<<" recurrence_s="<<slot.measured.recurrence
            <<" selection_s="<<slot.measured.selection;
        note(log);
        _resident-=slot.task.bytes;--_inflight;++_completed;slot.task=Task{};
      }catch(...) {
        slot.enabled=false;slot.usable=false;++_retries;
        if(!_first_failure)_first_failure=std::current_exception();
        std::ostringstream log;log<<"KPM multi-GPU K retry: K="<<slot.task.id<<" failed_device="<<slot.device;
        note(log);
        _pending.push_front(std::move(slot.task));slot.task=Task{};
      }
    }
    while(!_pending.empty()) {
      Slot* fastest=nullptr;
      for(auto& slot:_slots)if(slot->enabled &&
          (!fastest || slot->estimate(80)<fastest->estimate(80)))fastest=slot.get();
      if(!fastest) {
        // A device outside the original cap can replace failed workers;
        // the cap limits simultaneous execution, not the fallback choices.
        for(auto& slot:_slots)if(slot->usable &&
            (!fastest || slot->estimate(_pending.front().work)<fastest->estimate(_pending.front().work)))fastest=slot.get();
        if(fastest)fastest->enabled=true;
      }
      if(!fastest) {
        for(auto& slot:_slots)if(slot->future.valid())slot->future.wait();
        if(_first_failure)std::rethrow_exception(_first_failure);
        throw std::runtime_error("All K-queue devices failed");
      }
      const double now=kpm_wall_seconds();
      double horizon=std::max(now,fastest->future.valid()?fastest->expected:now);
      for(const auto& task:_pending)horizon+=fastest->estimate(task.work);
      if(_future>0)horizon+=fastest->estimate(_future);
      const double single_horizon=horizon;
      // Account for several comparable fast GPUs draining the queue. Using
      // only one fast GPU here could admit a slow straggler on a mixed node.
      int peers=0;double remaining=_future;
      for(const auto& task:_pending)remaining+=task.work;
      for(const auto& slot:_slots)if(slot->enabled && slot->estimate(80)<=2*fastest->estimate(80))++peers;
      if(peers>1) {
        double low=now,high=horizon;
        for(int iteration=0;iteration<32;++iteration) {
          const double middle=0.5*(low+high);double capacity=0;
          for(const auto& slot:_slots)if(slot->enabled && slot->estimate(80)<=2*fastest->estimate(80)) {
            const double ready=slot->future.valid()?std::max(now,slot->expected):now;
            capacity+=std::max(0.0,middle-ready)*80/slot->estimate(80);
          }
          if(capacity>=remaining)high=middle;else low=middle;
        }
        horizon=high;
      }
      Slot* next=nullptr;std::size_t chosen=0;double chosen_time=0;
      for(auto& slot:_slots)if(slot->enabled && !slot->future.valid()) {
        // Large K first on fast GPUs; smaller K can fill slow GPUs when a
        // large front task would create a straggler. Output order is separate.
        std::size_t candidate=_pending.size();
        for(std::size_t i=0;i<_pending.size();++i) {
          const double seconds=slot->estimate(_pending[i].work);
          const double deadline=slot->estimate(80)>2*fastest->estimate(80)?horizon:single_horizon;
          if(slot.get()!=fastest && seconds>0.8*(deadline-now))continue;
          if(candidate==_pending.size() || _pending[i].work>_pending[candidate].work)candidate=i;
        }
        if(candidate==_pending.size())continue;
        const double seconds=slot->estimate(_pending[candidate].work);
        if(!next || slot.get()==fastest || slot->estimate(80)<next->estimate(80)) {
          next=slot.get();chosen=candidate;chosen_time=seconds;
          if(next==fastest)break;
        }
      }
      if(!next)break;
      next->task=std::move(_pending[chosen]);_pending.erase(_pending.begin()+chosen);
      next->start=now;next->expected=now+next->estimate(next->task.work);next->measured=KTaskTimes{};
      std::ostringstream assignment;assignment<<"KPM multi-GPU K assigned: K="<<next->task.id
          <<" device="<<next->device<<" work="<<next->task.work<<" estimated_s="<<chosen_time;
      note(assignment);
      Slot* slot=next;
      slot->future=slot->worker->submit([slot] {
        try {slot->measured=slot->task.run(slot->bounded);}
        catch(...) {slot->end=kpm_wall_seconds();throw;}
        slot->end=kpm_wall_seconds();return 0;
      });
      std::size_t active=0;for(const auto& worker:_slots)if(worker->future.valid())++active;
      _peak_active=std::max(_peak_active,active);
    }
  }

  int _cap,_orders=0;double _future=0,_scale=1,_began=kpm_wall_seconds(),_producer_wait=0;
  bool _initialized=false;
  std::size_t _budget=0,_resident=0,_peak=0,_inflight=0,_completed=0,_retries=0,_peak_active=0;
  std::exception_ptr _first_failure,_fatal;
  std::mutex _mutex;std::condition_variable _changed;std::thread _dispatcher;
  bool _stop=false;
  std::vector<std::unique_ptr<Slot>> _slots;
  std::deque<Task> _pending;
};
}
#endif
