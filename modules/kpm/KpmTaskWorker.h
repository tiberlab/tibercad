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
 * \file KpmTaskWorker.h
 * \brief Compute-only worker lifetime and task submission.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_TASK_WORKER_H
#define TC_KPM_TASK_WORKER_H
#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <future>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <utility>
namespace kpm {
// Compute-only worker. MPI and Hamiltonian providers stay on the caller thread.
class TaskWorker {
 public:
  TaskWorker(std::function<void()> initialize,std::function<void()> finalize)
    : _initialize(std::move(initialize)),_finalize(std::move(finalize)),
      _thread([this] { loop(); }) {}
  TaskWorker(const TaskWorker&)=delete;
  TaskWorker& operator=(const TaskWorker&)=delete;
  ~TaskWorker() {
    {std::lock_guard<std::mutex> lock(_mutex);(void)lock;_stop=true;}
    _ready.notify_one();
    if(_thread.joinable())_thread.join();
  }
  std::future<int> submit(std::function<int()> operation) {
    std::packaged_task<int()> task([this,operation] {
      if(_startup_error)std::rethrow_exception(_startup_error);
      return operation();
    });
    auto result=task.get_future();
    {
      std::lock_guard<std::mutex> lock(_mutex);(void)lock;
      if(_stop || !_jobs.empty())throw std::logic_error("KPM compute worker queue is full");
      _jobs.emplace_back(std::move(task));
    }
    _ready.notify_one();return result;
  }
 private:
  void loop() noexcept {
    try {if(_initialize)_initialize();}catch(...){_startup_error=std::current_exception();}
    for(;;) {
      std::packaged_task<int()> job;
      {
        std::unique_lock<std::mutex> lock(_mutex);
        _ready.wait(lock,[this]{return _stop || !_jobs.empty();});
        if(_jobs.empty())break;
        job=std::move(_jobs.front());_jobs.pop_front();
      }
      job();
    }
    try {if(_finalize)_finalize();}catch(...){}
  }
  std::function<void()> _initialize,_finalize;
  std::exception_ptr _startup_error;
  std::mutex _mutex;
  std::condition_variable _ready;
  std::deque<std::packaged_task<int()>> _jobs;
  bool _stop=false;
  std::thread _thread;
};
}
#endif
