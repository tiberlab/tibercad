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
 * \file KpmTiming.h
 * \brief Profiling interfaces and aggregated KPM timing reports.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_TIMING_H
#define TC_KPM_TIMING_H
#include <string>
#include <vector>

// These indices also appear in KpmTiming.fh. All values are accumulated on
// compute/provider threads with serialized updates; clocks are monotonic wall time.
namespace kpm {
enum Phase {
  Assembly, Prepare, Bounds, CpuExpansion, GpuWall, GpuSetup, GpuSeeds,
  GpuUpload, GpuKernels, GpuDownload, GpuRelease,
  OpticalWall, OpticalCpu, CarrierWall, CarrierCpu, Reconstruction, CacheIo,
  GpuInit, GpuTune, GpuBounds, GpuWork, PipelineAssembly, PipelineOverlap, MpiWall, MpiCommunication, MpiCompute, FastChebTransform, OpticalCpuVectors, OpticalCpuContract, FastChebProjection, OpticalGpuVectors, OpticalGpuContract, FastChebGpuProjection, OpticalHostAdd, OpticalCpuValidation, OpticalCpuGridProjection, TbpmPropagation, TbpmFourier, ScalarInit, ScalarRecurrence, ScalarReduction, ScalarTuneDevice, ScalarLayoutHost, ScalarGraphBuild, ScalarValidation, ScalarReconCompute, ScalarFileOutput, ScalarBandEdges, GpuDynamicCalibration, GpuKQueueWall, CpuScalarPack, CpuScalarWork, CpuKQueueWall, CpuScalarInit, CpuScalarTune, CpuScalarReduce, CpuScalarCollect, PhaseCount
};
enum Counter { Fused, Streamed, Allocations, Launches, ScalarCalls, MinDimension,
  MaxDimension, MinProbes, MaxProbes, MinOrders, MaxOrders, MinNnz, MaxNnz,
  OperatorReuses, GpuOperatorReuses, ProviderReinits, ProviderKUpdates, ProviderHReuses,
  CsrCalls, BsrCalls, BsrFallbacks, BsrStoredEntries, BsrLogicalEntries, BsrTiledBatches, CsrCooperativeBatches, CsrSortedBatches, CpuBoundsCalls, GpuBoundsCalls, GpuBoundsFallbacks,
  PipelineJobs, MultiGpuCalls, MultiGpuFallbacks, OpticalCachedOrders, OpticalHistoryCalls, CommonDosReconstructions, MaxGpuDevices, OpticalOverlapTiles, CarrierHistoryCalls, CarrierCachedSteps, OpticalHReuses, MpiCalls, MpiWorkers, MpiBoundRetries,
  OpticalProbeBatches, OpticalGemmCalls, CarrierProbeBatches,
  OpticalFilterSteps, OpticalRecurrenceSteps, OpticalCustomLaunches, OpticalFilterReuses, FastChebRows, OpticalTiledBatches, OpticalDeviceRecords, OpticalDeviceTables, FastChebGpuBlasRows, FastChebGpuFftRows, OpticalCpuReducedRecords, OpticalRecordBatches, OpticalBatchedRecords, OpticalMaxBatchRecords, OpticalMaxBatchBlocks, OpticalStreamRecords, OpticalBlockRecords, OpticalCooperativeLaunches, OpticalCpuBlockCalls, OpticalCpuMaxProbeBlock, OpticalCpuRecordBatches, OpticalCpuBatchedRecords, OpticalCpuProbeWorkers, OpticalCpuContractionGroups, OpticalGpuGroupedGemms, OpticalGpuBatchResidentBlocks, FastChebCpuProjectionBatches, FastChebCpuProjectionGemms, OpticalGpuNarrowCacheBatches, OpticalGpuMaxRegisters, OpticalCpuGridRecords, OpticalCpuGridStreamProbes, OpticalCpuHistoryValues, ScalarGraphReplays, ScalarTrialKernels, CpuScalarSimdCalls, CpuScalarLanes, CpuScalarRhs, CpuScalarThreads, CpuScalarPacked, CounterCount };
}
extern "C" {
double kpm_wall_seconds();
void kpm_profile_add(int phase, double seconds);
double kpm_profile_value(int phase);
void kpm_profile_count(int counter, long long value);
void kpm_profile_max(int counter, long long value);
void kpm_profile_multi_fallback(const char* reason);
void kpm_profile_scalar_note(const char* message);
void kpm_profile_scalar(int dimension, int nonzeros, int probes, int orders);
void kpm_profile_reset();
void kpm_profile_finish();
int kpm_optical_gpu_begin(int count,int mask,double workspace_mb);
void kpm_optical_gpu_select(int kind,double factor);
int kpm_optical_gpu_consumed();
int kpm_optical_gpu_download(int kind,double* values);
void kpm_optical_gpu_end();
}
namespace kpm {
class PhaseTimer {
 public:
  explicit PhaseTimer(Phase phase, bool enabled=true) : _phase(phase), _start(enabled?kpm_wall_seconds():0), _running(enabled) {}
  ~PhaseTimer() { stop(); }
  void stop() { if (_running) { kpm_profile_add(_phase,kpm_wall_seconds()-_start);_running=false; } }
  PhaseTimer(const PhaseTimer&)=delete;
  PhaseTimer& operator=(const PhaseTimer&)=delete;
 private:
  Phase _phase; double _start; bool _running=true;
};
template <typename Operation>
auto timed_cache(Operation&& operation) -> decltype(operation()) {
  PhaseTimer timer(CacheIo);(void)timer;return operation();
}
std::vector<std::string> timing_report();
class TimingRun {
 public:
  TimingRun(bool root, void (*log)(const std::string&)) : _root(root),_log(log) { if(root)kpm_profile_reset(); }
  TimingRun(const TimingRun&)=delete;
  TimingRun& operator=(const TimingRun&)=delete;
  ~TimingRun() noexcept {
    if(!_root)return;
    kpm_profile_finish();
    try { for(const auto& line:timing_report())_log(line); } catch(...) {}
  }
 private:
  bool _root;void (*_log)(const std::string&);
};
}
#endif
