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
 * \file KpmCudaTiming.h
 * \brief CUDA timing helpers for KPM numerical stages.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_CUDA_TIMING_H
#define TC_KPM_CUDA_TIMING_H
#include "KpmTiming.h"
#include <cuda_runtime.h>
#include <stdexcept>
#include <vector>
#include <array>
namespace kpm {
inline void timing_check(cudaError_t status) {
  if(status!=cudaSuccess)throw std::runtime_error(std::string("CUDA timing: ")+cudaGetErrorString(status));
}
// Events are recycled across k-points. Collect at completion or bounded
// checkpoints, never once per polynomial order.
class CudaEventPool {
 public:
  CudaEventPool()=default;
  CudaEventPool(const CudaEventPool&)=delete;
  CudaEventPool& operator=(const CudaEventPool&)=delete;
  ~CudaEventPool(){for(auto event:_events)cudaEventDestroy(event);}
  cudaEvent_t at(std::size_t i) {
    while(_events.size()<=i) {
      cudaEvent_t event;timing_check(cudaEventCreate(&event));
      try {_events.push_back(event);} catch(...) {cudaEventDestroy(event);throw;}
    }
    return _events[i];
  }
 private:
  std::vector<cudaEvent_t> _events;
};
class CudaTimeline {
 public:
  CudaTimeline(cudaStream_t stream,CudaEventPool& events):_stream(stream),_events(events){}
  CudaTimeline(const CudaTimeline&)=delete;
  CudaTimeline& operator=(const CudaTimeline&)=delete;
  void begin(Phase phase,Phase aggregate=PhaseCount) {
    _phase=phase;_aggregate=aggregate;_first=_used++;timing_check(cudaEventRecord(_events.at(_first),_stream));
  }
  void end() {
    const auto last=_used++;timing_check(cudaEventRecord(_events.at(last),_stream));
    _segments.push_back({_phase,_aggregate,_first,last});
    // Bound driver-side event storage even for many optical/Lanczos tiles.
    if(_segments.size()>=256)collect();
  }
  void collect() {
    timing_check(cudaStreamSynchronize(_stream));
    for(const auto& part:_segments) {
      float milliseconds=0;timing_check(cudaEventElapsedTime(&milliseconds,_events.at(part.first),_events.at(part.last)));
      _seconds[part.phase]+=milliseconds*0.001;
      kpm_profile_add(part.phase,milliseconds*0.001);
      if(part.aggregate!=PhaseCount)kpm_profile_add(part.aggregate,milliseconds*0.001);
    }
    _segments.clear();_used=0;
  }
  double seconds(Phase phase) const { return _seconds[phase]; }
 private:
  std::array<double,PhaseCount> _seconds{};
  struct Segment{Phase phase,aggregate;std::size_t first,last;};
  cudaStream_t _stream;CudaEventPool& _events;
  std::vector<Segment> _segments;
  std::size_t _used=0,_first=0;Phase _phase=GpuKernels,_aggregate=PhaseCount;
};
}
#endif
