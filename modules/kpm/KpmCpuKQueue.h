/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_CPU_K_QUEUE_H
#define TC_KPM_CPU_K_QUEUE_H
#include "KpmMemory.h"
#include "KpmTiming.h"
#include <algorithm>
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
struct Context { CpuKQueue* pool=nullptr; std::uint64_t owner=0; };
// Storage lives in the numeric core, shared with the separately linked module.
inline Context& context() {return *static_cast<Context*>(kpm_cpu_pool_context());}
}
// A worker may control one K, but owns no fixed subset of compute threads.
// While waiting for its row/probe batch it executes ready rows of ANY K.
// Helpers never enter another K's Fortran frame (threadprivate prepared state).
class CpuKQueue {
  struct Task {std::size_t bytes=0;std::uint64_t order=0;std::function<void()> run;};
  using RowFunction=void(*)(void*,std::size_t);
  struct Batch {
    std::uint64_t owner;std::size_t count,next=0,done=0;
    RowFunction run;void* data;
  };
  struct Row {Batch* batch=nullptr;std::size_t index=0;};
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
    _batches.reserve(_threads-1);
    _coordinator=std::thread([this] {
#ifdef _OPENMP
      omp_set_dynamic(0);
#pragma omp parallel num_threads(_threads-1) proc_bind(spread)
      {
#pragma omp single
        {
          std::lock_guard<std::mutex> lock(_mutex);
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
        <<"; scheduling=oldest-ready-K rows/probe pairs before new K";
    kpm_profile_scalar_note(s.str().c_str());
    return true;
  }
  void reserve(std::size_t bytes) {
    const double began=kpm_wall_seconds();
    std::unique_lock<std::mutex> lock(_mutex);
    const auto available=[&] {return _fatal ||
        (_resident<=_budget && bytes<=_budget-_resident &&
         _inflight<static_cast<std::size_t>(workers()));};
    while(!available()) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else _changed.wait(lock,[&]{return available() || rows_ready();});
    }
    if(_fatal)std::rethrow_exception(_fatal);
    _producer_wait+=kpm_wall_seconds()-began;
  }
  void submit(std::size_t bytes,double /*work*/,std::function<void()> run) {
    {
      std::lock_guard<std::mutex> lock(_mutex);
      if(_fatal)std::rethrow_exception(_fatal);
      Task task;task.bytes=bytes;task.order=_sequence++;task.run=std::move(run);
      _pending.push_back(std::move(task));
      _resident+=bytes;++_inflight;_peak_bytes=std::max(_peak_bytes,_resident);
    }
    _changed.notify_all();
  }
  // Synchronous lifetime: data and row outputs remain live until ALL claimed
  // tasks complete. One descriptor per batch, no heap allocation per row task.
  void rows(std::size_t count,RowFunction run,void* data) {
    if(!count)return;
    Batch batch{cpu_tasks::context().owner,count,0,0,run,data};
    std::unique_lock<std::mutex> lock(_mutex);
    _batches.push_back(&batch);
    _changed.notify_all();
    while(batch.done<count) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else _changed.wait(lock,[&]{return batch.done==count || rows_ready();});
    }
    _batches.erase(std::find(_batches.begin(),_batches.end(),&batch));
  }
  template<class Function> void chunks(std::size_t count,const Function& function) {
    struct Work {const Function* function;};
    Work work{&function};
    rows(count,[](void* data,std::size_t i){(*static_cast<Work*>(data)->function)(i);},&work);
  }
  void finish() {
    if(!_started)return;
    std::unique_lock<std::mutex> lock(_mutex);
    while(!_fatal && _inflight) {
      Row row=take_row();
      if(row.batch)execute(row,lock);
      else _changed.wait(lock,[this]{return _fatal || !_inflight || rows_ready();});
    }
    if(_fatal)std::rethrow_exception(_fatal);
    const double wall=kpm_wall_seconds()-_began;
    kpm_profile_add(CpuKQueueWall,wall);
    std::ostringstream s;s<<"KPM CPU K queue: completed K="<<_completed
        <<"; peak concurrent="<<_peak_active<<"; numeric tasks="<<_row_tasks
        <<"; wall_s="<<wall<<"; producer wait_s="<<_producer_wait
        <<"; peak reserved MiB="<<_peak_bytes/1048576.0;
    kpm_profile_scalar_note(s.str().c_str());
  }
 private:
  // All scheduling state is protected by _mutex. Older resident K jobs get
  // first choice of helpers, so ready work completes before another K opens.
  bool rows_ready() const {
    for(const auto* b:_batches)if(b->next<b->count)return true;
    return false;
  }
  Row take_row() {
    Batch* chosen=nullptr;
    for(auto* b:_batches)if(b->next<b->count && (!chosen || b->owner<chosen->owner))chosen=b;
    if(!chosen)return {};
    ++_row_tasks;return {chosen,chosen->next++};
  }
  void execute(Row row,std::unique_lock<std::mutex>& lock) {
    lock.unlock();
    // Row callbacks are allocation-free numeric kernels; they must not throw
    // or call the scheduler recursively.
    row.batch->run(row.batch->data,row.index);
    lock.lock();
    if(++row.batch->done==row.batch->count)_changed.notify_all();
  }
  void stop() noexcept {
    {
      std::lock_guard<std::mutex> lock(_mutex);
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
        std::unique_lock<std::mutex> lock(_mutex);
        _changed.wait(lock,[this]{return _stop || _fatal || rows_ready() || !_pending.empty();});
        Row row=take_row();
        if(row.batch){execute(row,lock);continue;}
        if(_stop || _fatal)break;
        task=std::move(_pending.front());_pending.pop_front();++_running;
        _peak_active=std::max(_peak_active,_running);
      }
      context.owner=task.order;
      std::exception_ptr failure;
      try {task.run();}catch(...){failure=std::current_exception();}
      // No helper enters Fortran or owns these caches. Free symbolic state too,
      // before releasing the task's memory reservation.
      kpm_release_thread_state();
      const auto bytes=task.bytes;task=Task{};
      {
        std::lock_guard<std::mutex> lock(_mutex);
        --_running;--_inflight;_resident-=bytes;
        if(failure){if(!_fatal)_fatal=failure;}else ++_completed;
      }
      _changed.notify_all();
    }
    context={};
  }
  int _threads=1,_width=1;
  bool _eligible=false,_started=false,_stop=false,_ready=false;
  std::size_t _budget=0,_resident=0,_inflight=0,_running=0,_peak_active=0,_peak_bytes=0,_completed=0;
  std::uint64_t _sequence=0,_row_tasks=0;
  double _began=0,_producer_wait=0;
  std::mutex _mutex;std::condition_variable _changed;
  std::thread _coordinator;std::vector<Batch*> _batches;
  std::deque<Task> _pending;std::exception_ptr _fatal;
};
}
#endif
