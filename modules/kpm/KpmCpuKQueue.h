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
 * \file KpmCpuKQueue.h
 * \brief Shared CPU workers and bounded scheduling of independent K tasks.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_CPU_K_QUEUE_H
#define TC_KPM_CPU_K_QUEUE_H
#include "KpmMemory.h"
#include "KpmTiming.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <exception>
#include <functional>
#include <mutex>
#include <sstream>
#include <thread>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
extern "C" void kpm_release_thread_state();
extern "C" void* kpm_cpu_pool_context();
namespace kpm {
class CpuKQueue;
namespace cpu_tasks {
struct Context { CpuKQueue* pool=nullptr; std::uint64_t owner=0;double last_work=0; };
// Storage lives in the numeric core, shared with the separately linked module.
inline Context& context() {return *static_cast<Context*>(kpm_cpu_pool_context());}
}
// A worker may control one K, but owns no fixed subset of compute threads.
// While waiting for its row/probe batch it executes ready rows of ANY K.
// Helpers never enter another K's Fortran frame (threadprivate prepared state).
class CpuKQueue {
  struct Task {std::size_t bytes=0;std::uint64_t order=0;std::function<void()> run;};
  struct Job {std::uint64_t order;std::size_t slots;bool measured=false;};
  using RowFunction=void(*)(void*,std::size_t);
  struct Batch {
    std::uint64_t owner;std::size_t count,next=0,done=0,grain=1;int kind=0;
    RowFunction run;void* data;double kernel_seconds=0;
  };
  struct Row {Batch* batch=nullptr;std::size_t first=0,last=0;};
 public:
  CpuKQueue() {
#ifdef _OPENMP
    _threads=omp_get_max_threads();
    _eligible=_threads>=2 && !omp_in_parallel();
#endif
    const double headroom=host_memory_headroom();
    _budget=static_cast<std::size_t>(std::min(8192.0*1024*1024,
        std::isfinite(headroom)?std::max(1.0,headroom*0.25):512.0*1024*1024));
  }
  CpuKQueue(const CpuKQueue&)=delete;
  CpuKQueue& operator=(const CpuKQueue&)=delete;
  ~CpuKQueue() {stop();}
  int workers() const noexcept {return _width;}
  bool eligible() const noexcept {return _eligible;}
  bool admit(int n,int orders,std::size_t bytes) {
    if(_started && bytes>_budget) {
      finish();stop();_eligible=false;
      kpm_profile_scalar_note("KPM CPU K queue: serial fallback; task exceeds host budget");
    }
    if(_started)return true;
    if(!_eligible || n<1 || orders<2 || bytes>_budget)return false;
    _began=kpm_wall_seconds();
    // Bound K controllers and live row descriptors by the available workers.
    // Allocate before launching. The OpenMP team preserves runtime CPU places.
    _batches.reserve(_threads-1);_jobs.reserve(_threads-1);
    _coordinator=std::thread([this] {
#ifdef _OPENMP
      omp_set_dynamic(0);
#pragma omp parallel num_threads(_threads-1) proc_bind(spread)
      {
#pragma omp single
        {
          std::lock_guard<std::mutex> lock(_mutex);(void)lock;
          _width=omp_get_num_threads();_ready=true;_changed.notify_all();
        }
        loop();
      }
#endif
    });
    {
      std::unique_lock<std::mutex> lock(_mutex);
      _changed.wait(lock,[this]{return _ready;});
    }
#ifdef _OPENMP
    omp_set_num_threads(1); // The serial producer must not spawn a second team.
#endif
    _started=true;
    std::ostringstream s;s<<"KPM CPU K queue: shared workers="<<workers()
        <<"; producer threads=1; total thread budget="<<_threads
        <<"; host budget MiB="<<_budget/1048576.0
        <<"; scheduling=oldest-ready-K; grouped claims; demand-based K overlap";
    kpm_profile_scalar_note(s.str().c_str());
    return true;
  }
  void reserve(std::size_t bytes) {
    const double began=kpm_wall_seconds();
    std::unique_lock<std::mutex> lock(_mutex);
    _mutex_wait+=kpm_wall_seconds()-began;
    const auto available=[&] {return _fatal ||
        (_pending.empty() && _resident<=_budget && bytes<=_budget-_resident &&
         _inflight<static_cast<std::size_t>(workers()));};
    while(!available()) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else wait(lock,[&]{return available() || rows_ready();});
    }
    if(_fatal)std::rethrow_exception(_fatal);
    _producer_wait+=kpm_wall_seconds()-began;
  }
  void submit(std::size_t bytes,double /*work*/,std::function<void()> run) {
    {
      std::lock_guard<std::mutex> lock(_mutex);(void)lock;
      if(_fatal)std::rethrow_exception(_fatal);
      Task task;task.bytes=bytes;task.order=_sequence++;task.run=std::move(run);
      _pending.push_back(std::move(task));
      _resident+=bytes;++_inflight;_peak_bytes=std::max(_peak_bytes,_resident);
    }
    _changed.notify_all();
  }
  // Synchronous lifetime: data and row outputs remain live until ALL claimed
  // tasks complete. One descriptor per batch, no heap allocation per row task.
  double rows(std::size_t count,RowFunction run,void* data,int kind=0) {
    if(!count)return 0;
    const double began=kpm_wall_seconds();
    // Four waves per available CPU amortize mutex traffic while leaving
    // short claims for load balance. Numeric tile boundaries never change.
    const std::size_t waves=4*static_cast<std::size_t>(_width+1);
    const auto grain=1+(count-1)/waves;
    Batch batch{cpu_tasks::context().owner,count,0,0,grain,kind,run,data};
    std::unique_lock<std::mutex> lock(_mutex);
    _mutex_wait+=kpm_wall_seconds()-began;
    // Keep this demand estimate between polynomial steps: a short controller
    // reduction must not look like permanent lack of parallel work.
    for(auto& job:_jobs)if(job.order==batch.owner) {
      const auto exposed=std::min(count,static_cast<std::size_t>(_width));
      const auto slots=job.measured?std::max(job.slots,exposed):exposed;
      _demand=_demand-job.slots+slots;job.slots=slots;job.measured=true;break;
    }
    _logical[kind]+=count;++_batches_count[kind];
    _batches.push_back(&batch);_changed.notify_all();
    while(batch.done<count) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else wait(lock,[&]{return batch.done==count || rows_ready();});
    }
    _batches.erase(std::find(_batches.begin(),_batches.end(),&batch));
    _batch_elapsed[kind]+=kpm_wall_seconds()-began;
    return batch.kernel_seconds;
  }
  template<class Function> void chunks(std::size_t count,const Function& function) {
    struct Work {const Function* function;};
    Work work{&function};
    rows(count,[](void* data,std::size_t i){(*static_cast<Work*>(data)->function)(i);},&work,2);
  }
  void finish() {
    if(!_started || _finished)return;
    const double began=kpm_wall_seconds();
    std::unique_lock<std::mutex> lock(_mutex);
    _mutex_wait+=kpm_wall_seconds()-began;
    while(!_fatal && _inflight) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else wait(lock,[this]{return _fatal || !_inflight || rows_ready();});
    }
    if(_fatal)std::rethrow_exception(_fatal);
    const double wall=kpm_wall_seconds()-_began;
    // Join before reading sleep counters, including workers' final open waits.
    _stop=true;_changed.notify_all();lock.unlock();
    if(_coordinator.joinable())_coordinator.join();
    lock.lock();_finished=true;
    kpm_profile_add(CpuKQueueWall,wall);
    std::ostringstream s;s<<"KPM CPU K queue: completed K="<<_completed
        <<"; peak concurrent="<<_peak_active<<"; logical tiles="<<_row_tasks
        <<"; grouped claims="<<_claims[0]+_claims[1]+_claims[2]
        <<"; wall_s="<<wall<<"; producer backpressure_s="<<_producer_wait
        <<"; peak reserved MiB="<<_peak_bytes/1048576.0;
    kpm_profile_scalar_note(s.str().c_str());
    std::ostringstream worker;worker<<"KPM CPU K queue: worker elapsed sums (s): H rows="<<_kernel[0]
        <<"; first-touch="<<_kernel[1]<<"; phases="<<_kernel[2]
        <<"; mutex acquisition="<<_mutex_wait<<"; condition sleep/wakeup="<<_sleep
        <<"; claim selection="<<_selection;
    kpm_profile_scalar_note(worker.str().c_str());
    std::ostringstream batch;batch<<"KPM CPU K queue: batch elapsed sums (include helping/wait, s): H rows="
        <<_batch_elapsed[0]<<"; first-touch="<<_batch_elapsed[1]<<"; phases="<<_batch_elapsed[2]
        <<"; batches="<<_batches_count[0]<<"/"<<_batches_count[1]<<"/"<<_batches_count[2]
        <<"; logical tiles="<<_logical[0]<<"/"<<_logical[1]<<"/"<<_logical[2]
        <<"; claims="<<_claims[0]<<"/"<<_claims[1]<<"/"<<_claims[2];
    kpm_profile_scalar_note(batch.str().c_str());
    std::ostringstream latency;latency<<"KPM CPU K queue: K latency elapsed (s): min="<<_k_min
        <<"; max="<<_k_max<<"; sum="<<_k_sum
        <<"; producer helper_s="<<_producer_help;
    kpm_profile_scalar_note(latency.str().c_str());
  }
 private:
  // All scheduling state is protected by _mutex. Older resident K jobs get
  // first choice of helpers, so ready work completes before another K opens.
  bool rows_ready() const {
    for(const auto* b:_batches)if(b->next<b->count)return true;
    return false;
  }
  // One extra K can cover controller/reduction gaps; jobs exposing little
  // parallelism allow more K jobs. This does not partition CPU workers.
  bool can_launch() const {
    return !_pending.empty() && _demand<static_cast<std::size_t>(_width)+1;
  }
  template<class Predicate> void wait(std::unique_lock<std::mutex>& lock,Predicate ready) {
    if(ready())return;
    const double began=kpm_wall_seconds();
    _changed.wait(lock,ready);
    _sleep+=kpm_wall_seconds()-began; // includes CV wakeup/reacquisition
  }
  Row take_row() {
    const double began=kpm_wall_seconds();
    Batch* chosen=nullptr;
    for(auto* b:_batches)if(b->next<b->count && (!chosen || b->owner<chosen->owner))chosen=b;
    Row row;
    if(chosen) {
      row={chosen,chosen->next,chosen->next+std::min(chosen->grain,chosen->count-chosen->next)};
      chosen->next=row.last;
      _row_tasks+=row.last-row.first;++_claims[chosen->kind];
    }
    _selection+=kpm_wall_seconds()-began;return row;
  }
  void execute(Row row,std::unique_lock<std::mutex>& lock) {
    lock.unlock();
    const double began=kpm_wall_seconds();
    // No queue locks or allocations between adjacent numeric tiles.
    for(auto i=row.first;i<row.last;++i)row.batch->run(row.batch->data,i);
    const double ended=kpm_wall_seconds();
    lock.lock();_mutex_wait+=kpm_wall_seconds()-ended;
    _kernel[row.batch->kind]+=ended-began;
    row.batch->kernel_seconds+=ended-began;
    if(cpu_tasks::context().pool!=this)_producer_help+=ended-began;
    row.batch->done+=row.last-row.first;
    if(row.batch->done==row.batch->count)_changed.notify_all();
  }
  void stop() noexcept {
    {
      std::lock_guard<std::mutex> lock(_mutex);(void)lock;
      _stop=true;_pending.clear();
    }
    _changed.notify_all();
    if(_coordinator.joinable())_coordinator.join();
#ifdef _OPENMP
    if(_started)omp_set_num_threads(_threads);
#endif
    _started=false;
  }
  void loop() noexcept {
    auto& context=cpu_tasks::context();context.pool=this;
#ifdef _OPENMP
    // Preparation/reference fallbacks are serial on the K controller.
    // All expensive SoA row/probe work uses this pool, never nested teams.
    omp_set_dynamic(0);omp_set_num_threads(1);omp_set_max_active_levels(1);
#endif
    for(;;) {
      Task task;
      {
        const double began=kpm_wall_seconds();
        std::unique_lock<std::mutex> lock(_mutex);
        _mutex_wait+=kpm_wall_seconds()-began;
        wait(lock,[this]{return _stop || _fatal || rows_ready() || can_launch();});
        Row row=take_row();
        if(row.batch){execute(row,lock);continue;}
        if(_stop || _fatal)break;
        task=std::move(_pending.front());_pending.pop_front();++_running;
        _peak_active=std::max(_peak_active,_running);
        _jobs.push_back({task.order,static_cast<std::size_t>(_width)});_demand+=_width;
        _changed.notify_all(); // producer can prepare one lookahead K
      }
      const double task_began=kpm_wall_seconds();
      context.owner=task.order;
      std::exception_ptr failure;
      try {task.run();}catch(...){failure=std::current_exception();}
      // No helper enters Fortran or owns these caches. Free symbolic state too,
      // before releasing the task's memory reservation.
      kpm_release_thread_state();
      const auto bytes=task.bytes;task=Task{};
      {
        std::lock_guard<std::mutex> lock(_mutex);(void)lock;
        const auto job=std::find_if(_jobs.begin(),_jobs.end(),
            [&](const Job& job){return job.order==context.owner;});
        _demand-=job->slots;_jobs.erase(job);
        const double latency=kpm_wall_seconds()-task_began;
        if(!_completed)_k_min=latency;else _k_min=std::min(_k_min,latency);
        _k_max=std::max(_k_max,latency);_k_sum+=latency;
        --_running;--_inflight;_resident-=bytes;
        if(failure){if(!_fatal)_fatal=failure;}else ++_completed;
      }
      _changed.notify_all();
    }
    context={};
  }
  int _threads=1,_width=1;
  bool _eligible=false,_started=false,_stop=false,_ready=false,_finished=false;
  std::size_t _budget=0,_resident=0,_inflight=0,_running=0,_peak_active=0,_peak_bytes=0,_completed=0;
  std::uint64_t _sequence=0,_row_tasks=0;
  double _began=0,_producer_wait=0,_producer_help=0,_mutex_wait=0,_sleep=0,_selection=0;
  double _k_min=0,_k_max=0,_k_sum=0;
  std::size_t _demand=0;
  std::array<double,3> _kernel{},_batch_elapsed{};
  std::array<std::uint64_t,3> _logical{},_claims{},_batches_count{};
  std::mutex _mutex;std::condition_variable _changed;
  std::thread _coordinator;std::vector<Batch*> _batches;std::vector<Job> _jobs;
  std::deque<Task> _pending;std::exception_ptr _fatal;
};
}
#endif
