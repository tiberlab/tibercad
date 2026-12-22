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
 * \file ChebyshevKpmCuda.cu
 * \brief CUDA kernels and workspaces for scalar KPM moments.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "KpmCudaTiming.h"

#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cublas_v2.h>
#include "KpmTaskWorker.h"
#include <stdexcept>

#include <algorithm>
#include <atomic>
#include <array>
#include <cstddef>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <new>
#include <sstream>
#include <iomanip>
#include <utility>
#include <vector>

namespace
{
  constexpr int threads = 256;
  constexpr int warp_size = 32;
  constexpr int max_blocks = 512;
  constexpr int max_probe_lanes = 80;
  constexpr int rows_per_seed = 128;
  constexpr int steps_per_reduction = 16;
  static_assert(steps_per_reduction%2==0,"scalar graph chunks must preserve vector orientation");

  struct CudaError
  {
    const char* operation;
    cudaError_t status;
  };

  void check_cuda(cudaError_t status, const char* operation)
  {
    if (status != cudaSuccess)
      throw CudaError{operation, status};
  }

  class Stream
  {
    public:
      Stream()
      {
        check_cuda(cudaStreamCreateWithFlags(&_stream, cudaStreamNonBlocking), "create stream");
      }

      ~Stream() { cudaStreamDestroy(_stream); }

      Stream(const Stream&) = delete;
      Stream& operator=(const Stream&) = delete;

      cudaStream_t get() const { return _stream; }

    private:
      cudaStream_t _stream = nullptr;
  };

  template <typename T>
  class DeviceArray
  {
    public:
      DeviceArray() = default;
      explicit DeviceArray(std::size_t count) { reserve(count); }
      void reserve(std::size_t count)
      {
        if (count == 0) { release(); return; }
        if (count <= _capacity) return;
        release();
        check_cuda(cudaMalloc(reinterpret_cast<void**>(&_data), count * sizeof(T)), "allocate device memory");
        _capacity = count;
        kpm_profile_count(kpm::Allocations, 1);
      }
      void release()
      {
        if (_data) cudaFree(_data);
        _data = nullptr; _capacity = 0;
      }

      ~DeviceArray()
      {
        release();
      }

      DeviceArray(const DeviceArray&) = delete;
      DeviceArray& operator=(const DeviceArray&) = delete;

      T* get() const { return _data; }
      std::size_t capacity() const { return _capacity; }

      void upload(const void* data, std::size_t count, cudaStream_t stream) const
      {
        if (count != 0)
          check_cuda(cudaMemcpyAsync(_data, data, count * sizeof(T), cudaMemcpyHostToDevice, stream),
              "copy data to device");
      }

    private:
      T* _data = nullptr;
      std::size_t _capacity = 0;
  };

  struct ScalarChoice {
    int n=0, nnz=0, total=0, projections=0, orders=0, requested=1, cap=1;
    bool mirror=false, sorted=false, graph=false, graph_checked=false;
    int layout=0, width=1, kernel=0, grid=max_blocks;
    double chunk_ms=0;
  };
  struct ScalarSample {
    int n,nnz,orders,layout,width,kernel,grid,probes;bool separate;
    double milliseconds;
  };
  struct DeviceWorkTimes {double kernels=0,recurrence=0,reduction=0,upload=0,download=0,tuning=0;};
  struct Workspace
  {
    DeviceWorkTimes last_times;
    Stream stream;
    DeviceArray<int> rows, columns, mirror_rows, mirror_columns, mirror_entries, group, color, row_order;
    DeviceArray<cuDoubleComplex> values, phase, current, previous;
    DeviceArray<double> diagonal, products, fused_products;
    DeviceArray<std::uint64_t> seeds;
    DeviceArray<double2> partial;
    kpm::CudaEventPool events, tuning_events, scalar_events, init_events;
    std::vector<ScalarChoice> scalar_choices;
    std::vector<ScalarSample> scalar_samples;
    std::size_t sample_hits=0,sample_misses=0;
    DeviceArray<int> alternate_rows, alternate_columns;
    DeviceArray<cuDoubleComplex> alternate_values;
    std::vector<int> alternate_host_rows, alternate_host_columns;
    int alternate_block=0;
    // One bounded symbolic plan per device; never retain Hamiltonian values.
    std::vector<int> pattern_rows, pattern_columns, pattern_mirror_rows,
        pattern_mirror_columns, pattern_mirror_entries, pattern_bsr_rows, pattern_bsr_columns;
    int pattern_n = 0, pattern_block_size = 0;
    bool pattern_mirror = false, pattern_sorted = false;
    cudaDeviceProp properties{};
    cublasHandle_t bounds_blas = nullptr;
    int device = 0, kernel_timeout = 0;
    bool operator_ready = false, operator_blocks = false, operator_sorted = false;
    std::uint64_t operator_epoch = ~std::uint64_t(0);
    int operator_n = 0, operator_nnz = 0, operator_block_size = 1;
    std::size_t operator_rows = 0, operator_columns = 0, operator_values = 0;
    Workspace()
    {
      check_cuda(cudaGetDevice(&device), "inspect workspace device");
      check_cuda(cudaGetDeviceProperties(&properties, device), "inspect workspace limits");
      check_cuda(cudaDeviceGetAttribute(&kernel_timeout,cudaDevAttrKernelExecTimeout,device),
          "inspect kernel watchdog");
    }
    ~Workspace() { if (bounds_blas) cublasDestroy(bounds_blas); }
  };
  thread_local std::unique_ptr<Workspace> workspace;
  thread_local std::uint64_t operator_epoch = 0;

  void release_workspace()
  {
    if (!workspace) return;
    int previous = 0;
    const bool known = cudaGetDevice(&previous) == cudaSuccess;
    if (known && previous != workspace->device) cudaSetDevice(workspace->device);
    workspace.reset();
    if (known) cudaSetDevice(previous);
  }
  Workspace& get_workspace()
  {
    int device = 0;
    check_cuda(cudaGetDevice(&device), "inspect current workspace device");
    if (workspace && workspace->device != device) release_workspace();
    if (!workspace) workspace.reset(new Workspace);
    return *workspace;
  }

  // Scratch-only measurements; no stochastic production vectors are consumed.
  struct DynamicGpuProfile {
    struct Cost {int width,kernel,grid;double seconds;};
    int device=0,n=0,nnz=0,orders=0,block=1,preferred=1;
    bool mirror=false,separate=false,ready=false,usable=false;
    double calibration=0,correction=1,single_correction=1,overhead=0;
    bool single_observed=false;
    std::string name,reason;
    std::vector<Cost> costs;
    const Cost& plan_for(int units,int cap=max_probe_lanes) const {
      const Cost* best=nullptr;double seconds=std::numeric_limits<double>::infinity();
      for(const auto& cost:costs)if(cost.width<=cap) {
        const double estimate=(1+(units-1)/cost.width)*cost.seconds;
        if(estimate<seconds){seconds=estimate;best=&cost;}
      }
      if(!best)throw std::logic_error("dynamic GPU has no compatible calibrated width");
      return *best;
    }
    double time_for(int units) const {
      if(!units)return 0;
      const auto& cost=plan_for(units);
      return (1+(units-1)/cost.width)*cost.seconds*correction+overhead;
    }
    double single_time_for(int units) const {
      if(!units)return 0;
      const auto& cost=plan_for(units);
      return (1+(units-1)/cost.width)*cost.seconds*(single_observed?single_correction:correction)+overhead;
    }
    double rate() const {
      double best=0;
      for(const auto& cost:costs)best=std::max(best,cost.width/cost.seconds);
      return best/std::max(0.1,correction);
    }
    int capacity(double seconds,int limit) const {
      if(seconds<=overhead)return 0;
      int best=0;
      for(const auto& cost:costs) {
        const double count=std::floor((seconds-overhead)/(cost.seconds*correction));
        best=std::max(best,static_cast<int>(std::min<double>(limit,count*cost.width)));
      }
      return best;
    }
    void observe(int units,double wall,const DeviceWorkTimes& times,bool full_search=false) {
      // The full single-device tuner may select BSR/graphs. Keep that speed
      // separate from the bounded CSR queue model when deciding admission.
      auto& scale=full_search?single_correction:correction;
      const auto& cost=plan_for(units);
      const double predicted=std::max(1e-9,(1+(units-1)/cost.width)*cost.seconds*scale);
      const double actual=times.recurrence+times.reduction;
      if(actual>0) {
        scale*=0.75+0.25*std::max(0.5,std::min(2.0,actual/predicted));
        if(full_search)single_observed=true;
      }
      overhead=0.75*overhead+0.25*std::max(0.0,wall-actual-times.tuning);
    }
  };

  struct DeviceWorkers
  {
    std::vector<std::pair<int,std::unique_ptr<kpm::TaskWorker>>> workers;
    std::array<std::vector<DynamicGpuProfile>,2> profiles; // trace / projected workloads
    kpm::TaskWorker& get(int device)
    {
      for (auto& entry : workers) if (entry.first == device) return *entry.second;
      std::unique_ptr<kpm::TaskWorker> worker(new kpm::TaskWorker(
          [device] { check_cuda(cudaSetDevice(device), "select secondary GPU"); },
          [] { release_workspace(); }));
      workers.emplace_back(device, std::move(worker));
      return *workers.back().second;
    }
  };
  thread_local std::unique_ptr<DeviceWorkers> secondary_workers;
  thread_local bool multi_gpu_disabled = false;

  struct SparseMatrix
  {
    const int* rows;
    const int* columns;
    const cuDoubleComplex* values;
    const double* diagonal;
    const int* mirror_rows;
    const int* mirror_columns;
    const int* mirror_entries;
    int block_size, nonzeros;
    std::size_t shared_limit;
    const int* row_order = nullptr;
  };

  struct BlockCsr
  {
    std::vector<int> rows, columns;
    std::vector<cuDoubleComplex> values;
  };

  template <typename Visit>
  void visit_csr_row(int row, const int* rows, const int* columns, const int* mirror_rows,
      const int* mirror_columns, const int* mirror_entries, const Visit& visit)
  {
    visit(row, -1, false);
    for (int i = rows[row] - 1; i < rows[row + 1] - 1; ++i)
      visit(columns[i] - 1, i, false);
    if (mirror_rows)
      for (int i = mirror_rows[row] - 1; i < mirror_rows[row + 1] - 1; ++i)
        visit(mirror_columns[i] - 1, mirror_entries[i] - 1, true);
  }

  BlockCsr pack_blocks(int n, int block_size, int nnz, const int* rows, const int* columns,
      const void* values, const double* diagonal, const int* mirror_rows,
      const int* mirror_columns, const int* mirror_entries,
      const std::vector<int>* layout_rows = nullptr, const std::vector<int>* layout_columns = nullptr,
      std::string* rejection = nullptr)
  {
    if (block_size <= 1 || n % block_size != 0) {
      if(rejection)*rejection="block alignment";
      return {};
    }

    const int block_rows = n / block_size;
    const auto block_area = static_cast<std::size_t>(block_size) * block_size;
    const auto entries = (mirror_rows ? 2u : 1u) * static_cast<std::size_t>(nnz) + n;
    // At least the diagonal blocks are needed. Skip formats with over 50% padding.
    if (block_area > 2 * entries / block_rows) {
      if(rejection)*rejection="diagonal-block padding bound";
      return {};
    }

    BlockCsr bsr;
    if (layout_rows) { bsr.rows = *layout_rows; bsr.columns = *layout_columns; }
    else bsr.rows.push_back(0);
    std::vector<int> block_slot(block_rows, -1);

    const auto max_packed_blocks = std::min(2 * entries / block_area,
        static_cast<std::size_t>(std::numeric_limits<int>::max()));

    if (!layout_rows) for (int block = 0; block < block_rows; ++block)
    {
      const auto first_slot = bsr.rows.back();
      bool excess_padding = false;
      const auto add_column = [&](int column, int, bool)
      {
        auto& slot = block_slot[column / block_size];
        if (slot >= first_slot)
          return;
        if (bsr.columns.size() >= max_packed_blocks)
        {
          excess_padding = true;
          return;
        }
        slot = static_cast<int>(bsr.columns.size());
        bsr.columns.push_back(column / block_size);
      };
      for (int row = block * block_size; row < (block + 1) * block_size; ++row)
        visit_csr_row(row, rows, columns, mirror_rows, mirror_columns, mirror_entries, add_column);
      if (excess_padding) {
        if(rejection)*rejection="block padding exceeds 50% storage bound";
        return {};
      }
      bsr.rows.push_back(static_cast<int>(bsr.columns.size()));
    }

    bsr.values.assign(bsr.columns.size() * block_area, make_cuDoubleComplex(0.0, 0.0));
    const auto* raw = static_cast<const unsigned char*>(values);
    for (int block = 0; block < block_rows; ++block)
    {
      for (int i = bsr.rows[block]; i < bsr.rows[block + 1]; ++i)
        block_slot[bsr.columns[i]] = i;

      for (int row = block * block_size; row < (block + 1) * block_size; ++row)
      {
        const auto pack_entry = [&](int column, int entry, bool conjugate)
        {
          auto value = make_cuDoubleComplex(diagonal[row], 0.0);
          if (entry >= 0)
          {
            std::memcpy(&value, raw + static_cast<std::size_t>(entry) * sizeof(value), sizeof(value));
            if (conjugate)
              value = cuConj(value);
          }
          const auto slot = static_cast<std::size_t>(block_slot[column / block_size]);
          const auto offset = static_cast<std::size_t>(row % block_size) * block_size + column % block_size;
          auto& destination = bsr.values[slot * block_area + offset];
          destination = cuCadd(destination, value);
        };
        visit_csr_row(row, rows, columns, mirror_rows, mirror_columns, mirror_entries, pack_entry);
      }
    }
    return bsr;
  }

  __host__ __device__ std::uint64_t next_random_state(std::uint64_t state)
  {
    // The same xorshift64 stream as in ChebyshevKpm.f90.
    state ^= state << 13;
    state ^= state >> 7;
    return state ^ (state << 17);
  }

  std::uint64_t advance_chunk(std::uint64_t state)
  {
    // xorshift is linear over GF(2). Tabulate its exact 128-step transform
    // by input byte, so the host need not regenerate every GPU random value.
    // This is an integer identity, not an approximation or a different RNG.
    static const auto table = []() -> std::array<std::array<std::uint64_t, 256>, 8>
    {
      std::array<std::uint64_t, 64> basis{};
      for (int bit = 0; bit < 64; ++bit)
      {
        auto value = std::uint64_t(1) << bit;
        for (int i = 0; i < rows_per_seed; ++i) value = next_random_state(value);
        basis[bit] = value;
      }
      std::array<std::array<std::uint64_t, 256>, 8> result{};
      for (int byte = 0; byte < 8; ++byte)
        for (int value = 0; value < 256; ++value)
          for (int bit = 0; bit < 8; ++bit)
            if (value & (1 << bit)) result[byte][value] ^= basis[byte * 8 + bit];
      return result;
    }();
    std::uint64_t result = 0;
    for (int byte = 0; byte < 8; ++byte) result ^= table[byte][(state >> (byte * 8)) & 255];
    return result;
  }

  // Exact jump in the same xorshift stream, used only to partition probes.
  // powers[p] represents 2**p RNG steps over GF(2).
  std::uint64_t jump_random_state(std::uint64_t state, std::uint64_t steps)
  {
    const auto apply = [](const std::array<std::uint64_t,64>& basis, std::uint64_t x)
    {
      std::uint64_t result=0;
      for(int bit=0;bit<64;++bit) if(x & (std::uint64_t(1)<<bit)) result^=basis[bit];
      return result;
    };
    static const auto powers = [apply]
    {
      std::array<std::array<std::uint64_t,64>,64> result{};
      for(int bit=0;bit<64;++bit) result[0][bit]=next_random_state(std::uint64_t(1)<<bit);
      for(int p=1;p<64;++p) for(int bit=0;bit<64;++bit)
        result[p][bit]=apply(result[p-1],result[p-1][bit]);
      return result;
    }();
    for(int p=0;steps;++p,steps>>=1) if(steps & 1) state=apply(powers[p],state);
    return state;
  }

  __global__ void fill_probes(int n, int lanes, int probes, std::size_t seed_count,
      const std::uint64_t* seeds, cuDoubleComplex* vectors, const int* colors,
      int color_period, int first_probe)
  {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const int lane = index % lanes;
    if (index >= seed_count || lane >= probes)
      return;

    auto state = seeds[index];
    const std::size_t first_row = (index / lanes) * rows_per_seed;
    const std::size_t end_row = first_row + rows_per_seed < static_cast<std::size_t>(n) ?
        first_row + rows_per_seed : n;
    for (std::size_t row = first_row; row < end_row; ++row)
    {
      state = next_random_state(state);
      const unsigned int phase = state >> 62;
      const bool negative = colors && (__popc(colors[row] & ((first_probe + lane) % color_period)) & 1);
      const double sign = negative ? -1.0 : 1.0;
      const double real = sign * ((phase == 0) - (phase == 2));
      const double imag = sign * ((phase == 1) - (phase == 3));
      vectors[row * lanes + lane] = make_cuDoubleComplex(real, imag);
    }
  }

  __global__ void basis_probes(std::size_t count, int lanes, int probes, int projections,
      int first_probe, const int* first_orbital, double amplitude, cuDoubleComplex* vectors)
  {
    const auto index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index >= count) return;
    const int lane = index % lanes;
    const int probe = first_probe + lane;
    const auto row = index / lanes;
    const bool occupied = lane < probes &&
        row == static_cast<std::size_t>(first_orbital[probe % projections] - 1 + probe / projections);
    vectors[index] = make_cuDoubleComplex(occupied ? amplitude : 0.0, 0.0);
  }

  __global__ void project_probes(std::size_t count, int lanes, int probes, const int* group,
      const cuDoubleComplex* phase, int atoms, int orbitals_per_atom, int projections, int first_probe,
      const cuDoubleComplex* reference, cuDoubleComplex* vectors)
  {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const int lane = index % lanes;
    if (index >= count || lane >= probes)
      return;

    const auto row = index / lanes;
    const int channel = group[row];
    const auto projection = static_cast<std::size_t>((first_probe + lane) % projections);
    const auto atom = row / orbitals_per_atom;
    vectors[index] = channel == 0 ? make_cuDoubleComplex(0.0, 0.0) :
        cuCmul(phase[projection * atoms + atom], reference[static_cast<std::size_t>(channel - 1) * lanes + lane]);
  }

  template <int Lanes>
  __device__ double2 warp_sum(double2 sum)
  {
    for (int offset = warp_size / 2; offset >= Lanes; offset /= 2)
    {
      sum.x += __shfl_down_sync(0xffffffff, sum.x, offset);
      sum.y += __shfl_down_sync(0xffffffff, sum.y, offset);
    }
    return sum;
  }

  // Every thread participates. Return one sum per interleaved probe lane.
  template <int Lanes = 1>
  __device__ double2 block_sum(double2 sum)
  {
    constexpr int warps = threads / warp_size;
    __shared__ double2 warp_sums[warps * Lanes];
    const int lane = threadIdx.x % warp_size;
    const int warp = threadIdx.x / warp_size;

    sum = warp_sum<Lanes>(sum);
    if (lane < Lanes)
      warp_sums[warp * Lanes + lane] = sum;
    __syncthreads();

    if (warp == 0)
    {
      sum = make_double2(0.0, 0.0);
      for (int i = lane; i < warps * Lanes; i += warp_size)
      {
        sum.x += warp_sums[i].x;
        sum.y += warp_sums[i].y;
      }
      sum = warp_sum<Lanes>(sum);
    }
    return sum;
  }

  template <int Lanes>
  __device__ cuDoubleComplex sparse_product(const SparseMatrix& matrix, std::size_t row,
      const cuDoubleComplex* current, int lane)
  {
    const auto input = current[row * Lanes + lane];
    auto sum = make_cuDoubleComplex(0.0, 0.0);
    if (matrix.block_size > 1)
    {
      const auto size = static_cast<std::size_t>(matrix.block_size);
      const auto block = row / size;
      const auto row_offset = (row % size) * size;
      for (int entry = matrix.rows[block]; entry < matrix.rows[block + 1]; ++entry)
      {
        const auto col = static_cast<std::size_t>(matrix.columns[entry]) * size;
        const auto* block_row = matrix.values + static_cast<std::size_t>(entry) * size * size + row_offset;
        for (std::size_t j = 0; j < size; ++j)
          sum = cuCadd(sum, cuCmul(block_row[j], current[(col + j) * Lanes + lane]));
      }
    }
    else
    {
      sum = make_cuDoubleComplex(matrix.diagonal[row] * input.x, matrix.diagonal[row] * input.y);
      // The compacted CSR, including the optional Hermitian mirror, is one-based.
      for (int entry = matrix.rows[row] - 1; entry < matrix.rows[row + 1] - 1; ++entry)
      {
        const std::size_t col = matrix.columns[entry] - 1;
        sum = cuCadd(sum, cuCmul(matrix.values[entry], current[col * Lanes + lane]));
      }
      if (matrix.mirror_rows)
      {
        for (int entry = matrix.mirror_rows[row] - 1; entry < matrix.mirror_rows[row + 1] - 1; ++entry)
        {
          const std::size_t col = matrix.mirror_columns[entry] - 1;
          const auto value = cuConj(matrix.values[matrix.mirror_entries[entry] - 1]);
          sum = cuCadd(sum, cuCmul(value, current[col * Lanes + lane]));
        }
      }
    }

    return sum;
  }

  template <int Lanes, bool Sorted = false>
  __global__ void advance_probes(SparseMatrix matrix, int n, int probes, bool first_step,
      bool separate_projections, const cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial)
  {
    double2 products = make_double2(0.0, 0.0);
    const int lane = threadIdx.x % Lanes;
    const std::size_t stride = static_cast<std::size_t>(gridDim.x) * blockDim.x / Lanes;
    const std::size_t first_row =
        (static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x) / Lanes;

    if (lane < probes)
    {
      for (std::size_t slot = first_row; slot < static_cast<std::size_t>(n); slot += stride)
      {
        const auto row = Sorted ? static_cast<std::size_t>(matrix.row_order[slot]) : slot;
        const auto index = row * Lanes + lane;
        const auto input = current[index];
        auto sum = sparse_product<Lanes>(matrix, row, current, lane);

        if (!first_step)
        {
          // Each entry of the previous vector is read only by its writer.
          const auto old = previous[index];
          sum = make_cuDoubleComplex(2.0 * sum.x - old.x, 2.0 * sum.y - old.y);
        }
        previous[index] = sum;
        products.x += input.x * sum.x + input.y * sum.y;
        products.y += sum.x * sum.x + sum.y * sum.y;
      }
    }

    if (separate_projections)
    {
      const auto sums = block_sum<Lanes>(products);
      if (threadIdx.x < Lanes)
        partial[blockIdx.x * Lanes + lane] = sums;
    }
    else
    {
      const auto sums = block_sum(products);
      if (threadIdx.x == 0)
        partial[blockIdx.x] = sums;
    }
  }

  // Split long CSR rows across disjoint entry groups; retain independent probes.
  template <int Lanes, int Workers, bool Sorted = false>
  __global__ void advance_cooperative_probes(SparseMatrix matrix, int n, int probes, bool first_step,
      bool separate_projections, const cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial)
  {
    constexpr int row_teams = threads / (Lanes * Workers);
    __shared__ cuDoubleComplex sums[threads];
    const int lane = threadIdx.x % Lanes;
    const int worker = (threadIdx.x / Lanes) % Workers;
    const int local_row = threadIdx.x / (Lanes * Workers);
    double2 products = make_double2(0.0, 0.0);
    for (std::size_t base = static_cast<std::size_t>(blockIdx.x) * row_teams;
        base < static_cast<std::size_t>(n); base += static_cast<std::size_t>(gridDim.x) * row_teams)
    {
      const auto slot = base + local_row;
      const auto row = Sorted && slot < static_cast<std::size_t>(n) ?
          static_cast<std::size_t>(matrix.row_order[slot]) : slot;
      auto sum = make_cuDoubleComplex(0.0, 0.0);
      if (row < static_cast<std::size_t>(n) && lane < probes)
      {
        if (worker == 0)
        {
          const auto input = current[row * Lanes + lane];
          sum = make_cuDoubleComplex(matrix.diagonal[row] * input.x, matrix.diagonal[row] * input.y);
        }
        for (int entry = matrix.rows[row] - 1 + worker; entry < matrix.rows[row + 1] - 1; entry += Workers)
          sum = cuCadd(sum, cuCmul(matrix.values[entry],
              current[static_cast<std::size_t>(matrix.columns[entry] - 1) * Lanes + lane]));
        if (matrix.mirror_rows)
          for (int entry = matrix.mirror_rows[row] - 1 + worker;
              entry < matrix.mirror_rows[row + 1] - 1; entry += Workers)
            sum = cuCadd(sum, cuCmul(cuConj(matrix.values[matrix.mirror_entries[entry] - 1]),
                current[static_cast<std::size_t>(matrix.mirror_columns[entry] - 1) * Lanes + lane]));
      }
      sums[threadIdx.x] = sum;
      __syncthreads();
      if (worker == 0 && row < static_cast<std::size_t>(n) && lane < probes)
      {
        for (int other = 1; other < Workers; ++other)
          sum = cuCadd(sum, sums[threadIdx.x + other * Lanes]);
        const auto index = row * Lanes + lane;
        const auto input = current[index];
        if (!first_step)
        {
          const auto old = previous[index];
          sum = make_cuDoubleComplex(2.0 * sum.x - old.x, 2.0 * sum.y - old.y);
        }
        previous[index] = sum;
        products.x += input.x * sum.x + input.y * sum.y;
        products.y += sum.x * sum.x + sum.y * sum.y;
      }
      __syncthreads();
    }
    if (separate_projections)
    {
      const auto total = block_sum<Lanes>(products);
      if (threadIdx.x < Lanes) partial[blockIdx.x * Lanes + lane] = total;
    }
    else
    {
      const auto total = block_sum(products);
      if (threadIdx.x == 0) partial[blockIdx.x] = total;
    }
  }

  // A CTA owns a tile of orbital rows and independent probe lanes.
  // Cache each neighbor atom's probe block once in shared memory and reuse it
  // across all orbital rows in the tile. The matrix remains double complex.
  template <int Lanes>
  __global__ void advance_block_probes(SparseMatrix matrix, int n, int probes, bool first_step,
      bool separate_projections, const cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial)
  {
    extern __shared__ cuDoubleComplex neighbor[];
    constexpr int row_lanes = threads / Lanes;
    const int lane = threadIdx.x % Lanes;
    const int local_row = threadIdx.x / Lanes;
    const int size = matrix.block_size;
    const int tiles = 1 + (size - 1) / row_lanes;
    const std::size_t groups = static_cast<std::size_t>(n / size) * tiles;
    double2 products = make_double2(0.0, 0.0);
    for (std::size_t group = blockIdx.x; group < groups; group += gridDim.x)
    {
      const auto block = group / tiles;
      const int orbital = (group % tiles) * row_lanes + local_row;
      const auto row = block * size + orbital;
      const bool active = orbital < size && lane < probes;
      auto sum = make_cuDoubleComplex(0.0, 0.0);
      for (int entry = matrix.rows[block]; entry < matrix.rows[block + 1]; ++entry)
      {
        const auto col = static_cast<std::size_t>(matrix.columns[entry]) * size;
        for (int i = threadIdx.x; i < size * Lanes; i += threads)
          neighbor[i] = i % Lanes < probes ? current[col * Lanes + i] : make_cuDoubleComplex(0.0, 0.0);
        __syncthreads();
        if (active)
        {
          const auto* values = matrix.values +
              (static_cast<std::size_t>(entry) * size + orbital) * size;
          for (int j = 0; j < size; ++j)
            sum = cuCadd(sum, cuCmul(values[j], neighbor[j * Lanes + lane]));
        }
        __syncthreads(); // All readers finish before the next neighbor overwrites it.
      }
      if (active)
      {
        const auto index = row * Lanes + lane;
        const auto input = current[index];
        if (!first_step)
        {
          const auto old = previous[index];
          sum = make_cuDoubleComplex(2.0 * sum.x - old.x, 2.0 * sum.y - old.y);
        }
        previous[index] = sum;
        products.x += input.x * sum.x + input.y * sum.y;
        products.y += sum.x * sum.x + sum.y * sum.y;
      }
    }
    if (separate_projections)
    {
      const auto sums = block_sum<Lanes>(products);
      if (threadIdx.x < Lanes) partial[blockIdx.x * Lanes + lane] = sums;
    }
    else
    {
      const auto sums = block_sum(products);
      if (threadIdx.x == 0) partial[blockIdx.x] = sums;
    }
  }


  // Two RHS per physical lane. H entries are loaded once for both RHS;
  // reductions retain 32 physical lanes, with a separate sum for each half.
  __global__ void advance_rhs64(SparseMatrix matrix,int n,int probes,bool first_step,
      bool separate,const cuDoubleComplex* current,cuDoubleComplex* previous,double2* partial)
  {
    const int lane=threadIdx.x%32;
    const auto stride=static_cast<std::size_t>(gridDim.x)*(threads/32);
    double2 product[2]={{0,0},{0,0}};
    for(std::size_t row=static_cast<std::size_t>(blockIdx.x)*(threads/32)+threadIdx.x/32;
        row<static_cast<std::size_t>(n);row+=stride)
    {
      cuDoubleComplex sum[2]={{0,0},{0,0}};
      const auto add=[&](int column,cuDoubleComplex value) {
        #pragma unroll
        for(int half=0;half<2;++half) {
          const int rhs=lane+32*half;
          if(rhs<probes)sum[half]=cuCadd(sum[half],cuCmul(value,current[static_cast<std::size_t>(column)*64+rhs]));
        }
      };
      if(matrix.block_size>1) {
        const int size=matrix.block_size,block=row/size;
        for(int entry=matrix.rows[block];entry<matrix.rows[block+1];++entry)
          for(int j=0;j<size;++j)
            add(matrix.columns[entry]*size+j,matrix.values[static_cast<std::size_t>(entry)*size*size+(row%size)*size+j]);
      } else {
        add(row,make_cuDoubleComplex(matrix.diagonal[row],0));
        for(int e=matrix.rows[row]-1;e<matrix.rows[row+1]-1;++e)add(matrix.columns[e]-1,matrix.values[e]);
        if(matrix.mirror_rows)
          for(int e=matrix.mirror_rows[row]-1;e<matrix.mirror_rows[row+1]-1;++e)
            add(matrix.mirror_columns[e]-1,cuConj(matrix.values[matrix.mirror_entries[e]-1]));
      }
      #pragma unroll
      for(int half=0;half<2;++half) {
        const int rhs=lane+32*half;
        if(rhs<probes) {
          const auto index=row*64+rhs;
          const auto input=current[index];
          auto value=sum[half];
          if(!first_step)value=make_cuDoubleComplex(2*value.x-previous[index].x,2*value.y-previous[index].y);
          previous[index]=value;
          product[half].x+=input.x*value.x+input.y*value.y;
          product[half].y+=value.x*value.x+value.y*value.y;
        }
      }
    }
    if(separate) {
      auto sum=block_sum<32>(product[0]);
      if(threadIdx.x<32)partial[static_cast<std::size_t>(blockIdx.x)*64+lane]=sum;
      __syncthreads(); // The second reduction reuses block_sum's shared array.
      sum=block_sum<32>(product[1]);
      if(threadIdx.x<32)partial[static_cast<std::size_t>(blockIdx.x)*64+32+lane]=sum;
    } else {
      auto sum=block_sum(make_double2(product[0].x+product[1].x,product[0].y+product[1].y));
      if(threadIdx.x==0)partial[blockIdx.x]=sum;
    }
  }


  // Five RHS per physical lane: compact widths without power-of-two padding.
  template<int Lanes>
  __global__ void advance_packed_rhs(SparseMatrix matrix,int n,int probes,bool first_step,
      bool separate,const cuDoubleComplex* current,cuDoubleComplex* previous,double2* partial)
  {
    constexpr int Items=5,Width=Lanes*Items;
    const int lane=threadIdx.x%Lanes;
    double2 products[Items];
    #pragma unroll
    for(int item=0;item<Items;++item)products[item]=make_double2(0,0);
    const auto stride=static_cast<std::size_t>(gridDim.x)*(threads/Lanes);
    for(std::size_t row=static_cast<std::size_t>(blockIdx.x)*(threads/Lanes)+threadIdx.x/Lanes;
        row<static_cast<std::size_t>(n);row+=stride) {
      cuDoubleComplex sums[Items];
      #pragma unroll
      for(int item=0;item<Items;++item)sums[item]=make_cuDoubleComplex(0,0);
      const auto add=[&](int column,cuDoubleComplex value) {
        #pragma unroll
        for(int item=0;item<Items;++item) {
          const int rhs=lane+Lanes*item;
          if(rhs<probes)sums[item]=cuCadd(sums[item],cuCmul(value,current[static_cast<std::size_t>(column)*Width+rhs]));
        }
      };
      if(matrix.block_size>1) {
        const int size=matrix.block_size,block=row/size;
        for(int e=matrix.rows[block];e<matrix.rows[block+1];++e)
          for(int j=0;j<size;++j)
            add(matrix.columns[e]*size+j,matrix.values[static_cast<std::size_t>(e)*size*size+(row%size)*size+j]);
      } else {
        add(row,make_cuDoubleComplex(matrix.diagonal[row],0));
        for(int e=matrix.rows[row]-1;e<matrix.rows[row+1]-1;++e)add(matrix.columns[e]-1,matrix.values[e]);
        if(matrix.mirror_rows)
          for(int e=matrix.mirror_rows[row]-1;e<matrix.mirror_rows[row+1]-1;++e)
            add(matrix.mirror_columns[e]-1,cuConj(matrix.values[matrix.mirror_entries[e]-1]));
      }
      #pragma unroll
      for(int item=0;item<Items;++item) {
        const int rhs=lane+Lanes*item;
        if(rhs<probes) {
          const auto index=row*Width+rhs;
          const auto input=current[index];
          auto value=sums[item];
          if(!first_step)value=make_cuDoubleComplex(2*value.x-previous[index].x,2*value.y-previous[index].y);
          previous[index]=value;
          products[item].x+=input.x*value.x+input.y*value.y;
          products[item].y+=value.x*value.x+value.y*value.y;
        }
      }
    }
    if(separate) {
      #pragma unroll
      for(int item=0;item<Items;++item) {
        const auto sum=block_sum<Lanes>(products[item]);
        if(threadIdx.x<Lanes)partial[static_cast<std::size_t>(blockIdx.x)*Width+item*Lanes+lane]=sum;
        __syncthreads(); // Each item reuses the same reduction storage.
      }
    } else {
      auto total=make_double2(0,0);
      #pragma unroll
      for(int item=0;item<Items;++item){total.x+=products[item].x;total.y+=products[item].y;}
      total=block_sum(total);
      if(threadIdx.x==0)partial[blockIdx.x]=total;
    }
  }

  __global__ void scalar_trial_vectors(std::size_t count,int width,int n,
      cuDoubleComplex* current,cuDoubleComplex* previous)
  {
    for(std::size_t i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;i<count;
        i+=static_cast<std::size_t>(gridDim.x)*blockDim.x) {
      // Deterministic scratch only; no simulation seed or RNG state is touched.
      const double amplitude=rsqrt(static_cast<double>(n));
      const double sign=((i/width)^(i%width))&1 ? -amplitude:amplitude;
      current[i]=make_cuDoubleComplex(sign,0);previous[i]=make_cuDoubleComplex(0,0);
    }
  }

  __global__ void expand_scalar_csr(SparseMatrix source,int n,const int* full_rows,
      int* full_columns,cuDoubleComplex* full_values)
  {
    for(int row=blockIdx.x*blockDim.x+threadIdx.x;row<n;row+=gridDim.x*blockDim.x) {
      int target=full_rows[row]-1;
      for(int e=source.rows[row]-1;e<source.rows[row+1]-1;++e,++target) {
        full_columns[target]=source.columns[e];full_values[target]=source.values[e];
      }
      if(source.mirror_rows)
        for(int e=source.mirror_rows[row]-1;e<source.mirror_rows[row+1]-1;++e,++target) {
          full_columns[target]=source.mirror_columns[e];
          full_values[target]=cuConj(source.values[source.mirror_entries[e]-1]);
        }
    }
  }

  __global__ void reduce_products(const double2* partial, int blocks, int first_step,
      int num_moments, int first_probe, int projections, int probes, int partial_lanes, double* products)
  {
    const int slot = blockIdx.x;
    const int first_lane = blockIdx.y;
    const int lanes_to_sum = projections > 1 ? probes : 1;
    double2 sum = make_double2(0.0, 0.0);
    for (int i = threadIdx.x; i < blocks; i += blockDim.x)
    {
      for (int lane = first_lane; lane < lanes_to_sum; lane += projections)
      {
        const auto value = partial[(slot * blocks + i) * partial_lanes + lane];
        sum.x += value.x;
        sum.y += value.y;
      }
    }

    sum = block_sum(sum);
    if (threadIdx.x == 0)
    {
      const auto projection = static_cast<std::size_t>((first_probe + first_lane) % projections);
      double* projected_products = products + projection * num_moments;
      const int step = first_step + slot;
      projected_products[2 * step - 1] += sum.x;
      if (step <= (num_moments - 1) / 2)
        projected_products[2 * step] += sum.y;
    }
  }

  // Each block owns an independent probe and both recurrence vectors.
  // Synchronization never crosses blocks; unlike a persistent multi-block
  // kernel this is valid on Kepler as well as newer GPUs.
  __global__ void fused_probes(SparseMatrix matrix, int n, int probes, int orders,
      int first_probe, int projections, int groups, const int* group,
      const cuDoubleComplex* phase, int atoms, int orbitals_per_atom,
      const std::uint64_t* seeds, const int* colors, int color_period,
      double basis_amplitude, double* products)
  {
    extern __shared__ cuDoubleComplex vectors[];
    auto* current = vectors;
    auto* previous = vectors + n;
    const int probe = first_probe + blockIdx.x;
    const int projection = probe % projections;
    for (int row = threadIdx.x; row < n; row += blockDim.x)
    {
      auto value = make_cuDoubleComplex(0.0, 0.0);
      if (groups < 0)
      {
        if (row == group[projection] - 1 + probe / projections)
          value.x = basis_amplitude;
      }
      else
      {
        const int random_row = groups > 0 ? group[row] - 1 : row;
        if (random_row >= 0)
        {
          auto state = seeds[static_cast<std::size_t>(random_row / rows_per_seed) * probes + blockIdx.x];
          for (int j = 0; j <= random_row % rows_per_seed; ++j) state = next_random_state(state);
          const unsigned int angle = state >> 62;
          const bool negative = colors && (__popc(colors[random_row] & (probe % color_period)) & 1);
          const double sign = negative ? -1.0 : 1.0;
          value = make_cuDoubleComplex(sign * ((angle == 0) - (angle == 2)),
              sign * ((angle == 1) - (angle == 3)));
          if (groups > 0)
            value = cuCmul(phase[static_cast<std::size_t>(projection) * atoms + row / orbitals_per_atom], value);
        }
      }
      current[row] = value;
    }
    __syncthreads();
    for (int step = 1; step <= orders / 2; ++step)
    {
      double2 sum = make_double2(0.0, 0.0);
      for (int row = threadIdx.x; row < n; row += blockDim.x)
      {
        const auto input = current[row];
        auto next = sparse_product<1>(matrix, row, current, 0);
        if (step > 1)
          next = make_cuDoubleComplex(2.0 * next.x - previous[row].x, 2.0 * next.y - previous[row].y);
        previous[row] = next;
        sum.x += input.x * next.x + input.y * next.y;
        sum.y += next.x * next.x + next.y * next.y;
      }
      const auto reduced = block_sum(sum);
      if (threadIdx.x == 0)
      {
        auto* output = products + static_cast<std::size_t>(blockIdx.x) * orders;
        output[2 * step - 1] = reduced.x;
        if (step <= (orders - 1) / 2) output[2 * step] = reduced.y;
      }
      // All reads of current and the reduction scratch must finish before
      // either buffer can become the next iteration's write destination.
      __syncthreads();
      auto* spare = current; current = previous; previous = spare;
    }
  }

  __global__ void accumulate_fused(const double* partial, int probes, int orders,
      int first_probe, int projections, double* products)
  {
    const auto count = static_cast<std::size_t>(orders) * projections;
    for (std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
        index < count; index += static_cast<std::size_t>(gridDim.x) * blockDim.x)
    {
      const int order = index % orders;
      if (order == 0) continue;
      const int projection = index / orders;
      int first = projection - first_probe % projections;
      if (first < 0) first += projections;
      double sum = 0.0;
      // Fixed probe order avoids atomics and nondeterministic accumulation.
      for (std::size_t probe = first; probe < static_cast<std::size_t>(probes); probe += projections)
        sum += partial[probe * orders + order];
      products[index] += sum;
    }
  }

  void normalize_products(double* moments, int num_moments, int num_probes, double trace_weight)
  {
    // Chebyshev product identities give two moments for each new recurrence vector.
    const double first = moments[1];
    moments[0] = trace_weight;
    moments[1] = first / num_probes;
    const auto moment_count = static_cast<std::size_t>(num_moments);
    for (std::size_t order = 2; order < moment_count; order += 2)
    {
      moments[order] = 2.0 * (moments[order] / num_probes) - trace_weight;
      if (order + 1 < moment_count)
        moments[order + 1] = (2.0 * moments[order + 1] - first) / num_probes;
    }
  }

  int probe_lanes(int probes)
  {
    int lanes=1;while(lanes<probes && lanes<64)lanes*=2;
    return lanes<probes?80:lanes;
  }
  std::vector<int> scalar_widths(int cap) {
    std::vector<int> result;
    for(int width=1;width<=std::min(cap,64);width*=2)result.push_back(width);
    for(int width:{20,80})if(width<=cap)result.push_back(width);
    std::sort(result.begin(),result.end());return result;
  }
  int scalar_tail_width(int count,int cap) {
    for(int width:scalar_widths(cap))if(width>=count)return width;
    throw std::logic_error("scalar tail exceeds allocated RHS capacity");
  }
  bool scalar_packed(int width){return width==20 || width==64 || width==80;}
  int scalar_default_kernel(int width){return width==20?8:(width==80?9:(width==64?7:0));}
  int scalar_blocks(const ScalarChoice& choice,const SparseMatrix& matrix,int n)
  {
    const int lanes=choice.width==20?4:(choice.width==80?16:std::min(choice.width,32));
    const int rows=threads/lanes;
    const int workers=choice.kernel==6?2:(choice.kernel==2||choice.kernel==4?choice.kernel:1);
    const auto groups=choice.kernel==1?static_cast<std::size_t>(n/matrix.block_size)*
        (1+(matrix.block_size-1)/rows):static_cast<std::size_t>(1+(n-1)/(rows/workers));
    return static_cast<int>(std::min<std::size_t>(choice.grid,groups));
  }

  template<int Lanes>
  void launch_scalar_lanes(const ScalarChoice& c,const SparseMatrix& matrix,int n,int probes,
      bool first,bool separate,const cuDoubleComplex* current,cuDoubleComplex* previous,
      double2* partial,cudaStream_t q)
  {
    const int blocks=scalar_blocks(c,matrix,n);
    if(c.kernel==1)
      advance_block_probes<Lanes><<<blocks,threads,static_cast<std::size_t>(matrix.block_size)*Lanes*sizeof(cuDoubleComplex),q>>>(
          matrix,n,probes,first,separate,current,previous,partial);
    else if(c.kernel==2)
      advance_cooperative_probes<Lanes,2><<<blocks,threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);
    else if(c.kernel==4)
      advance_cooperative_probes<Lanes,4><<<blocks,threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);
    else if(c.kernel==5)
      advance_probes<Lanes,true><<<blocks,threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);
    else if(c.kernel==6)
      advance_cooperative_probes<Lanes,2,true><<<blocks,threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);
    else
      advance_probes<Lanes><<<blocks,threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);
  }
  void launch_scalar(const ScalarChoice& c,const SparseMatrix& matrix,int n,int probes,bool first,
      bool separate,const cuDoubleComplex* current,cuDoubleComplex* previous,double2* partial,cudaStream_t q)
  {
    switch(c.width) {
      case 1:launch_scalar_lanes<1>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 2:launch_scalar_lanes<2>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 4:launch_scalar_lanes<4>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 8:launch_scalar_lanes<8>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 16:launch_scalar_lanes<16>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 32:launch_scalar_lanes<32>(c,matrix,n,probes,first,separate,current,previous,partial,q);break;
      case 20:advance_packed_rhs<4><<<scalar_blocks(c,matrix,n),threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);break;
      case 80:advance_packed_rhs<16><<<scalar_blocks(c,matrix,n),threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);break;
      case 64:advance_rhs64<<<scalar_blocks(c,matrix,n),threads,0,q>>>(matrix,n,probes,first,separate,current,previous,partial);break;
      default:throw std::logic_error("invalid scalar RHS width");
    }
    check_cuda(cudaGetLastError(),"launch scalar recurrence");
  }

  const char* scalar_kernel_name(int kernel) {
    switch(kernel) {case 1:return "BSR-tiled";case 2:return "CSR-coop2";case 4:return "CSR-coop4";
      case 5:return "CSR-sorted";case 6:return "CSR-sorted-coop2";case 7:return "dual-RHS64";case 8:return "packed-RHS20";case 9:return "packed-RHS80";default:return "row";}
  }
  std::string scalar_layout_name(int layout) {
    return layout==0?"input-CSR":layout==1?"full-CSR":"BSR"+std::to_string(layout);
  }
  void scalar_note(const std::string& note) { kpm_profile_scalar_note(note.c_str()); }

  struct ScalarGraph {
#if CUDART_VERSION >= 10000
    cudaGraph_t graph=nullptr;
    cudaGraphExec_t executable=nullptr;
    ~ScalarGraph(){if(executable)cudaGraphExecDestroy(executable);if(graph)cudaGraphDestroy(graph);}
    bool build(const ScalarChoice& c,const SparseMatrix& matrix,int n,int probes,bool separate,Workspace& work,bool swapped=false)
    {
      const auto q=work.stream.get();
      auto status=cudaStreamBeginCapture(q,cudaStreamCaptureModeThreadLocal);
      if(status!=cudaSuccess){cudaGetLastError();return false;}
      try {
        auto* current=swapped?work.previous.get():work.current.get();
        auto* previous=swapped?work.current.get():work.previous.get();
        const int blocks=scalar_blocks(c,matrix,n),lanes=separate?c.width:1;
        for(int step=0;step<steps_per_reduction;++step) {
          launch_scalar(c,matrix,n,probes,false,separate,current,previous,work.partial.get()+step*blocks*lanes,q);
          std::swap(current,previous);
        }
      } catch(...) {
        cudaStreamEndCapture(q,&graph);cudaGetLastError();return false;
      }
      status=cudaStreamEndCapture(q,&graph);
      if(status==cudaSuccess)status=cudaGraphInstantiate(&executable,graph,nullptr,nullptr,0);
      if(status!=cudaSuccess){cudaGetLastError();return false;}
      return true;
    }
    void launch(cudaStream_t q){
      check_cuda(cudaGraphLaunch(executable,q),"launch scalar recurrence graph");
      kpm_profile_count(kpm::ScalarGraphReplays,1);
    }
#else
    bool build(const ScalarChoice&,const SparseMatrix&,int,int,bool,Workspace&,bool=false){return false;}
    void launch(cudaStream_t){throw std::logic_error("CUDA Graph unavailable");}
#endif
    ScalarGraph()=default;
    ScalarGraph(const ScalarGraph&)=delete;
  };

  void reset_scalar_trial(int n,int width,int orders,int projections,Workspace& w)
  {
    const auto count=static_cast<std::size_t>(n)*width;
    scalar_trial_vectors<<<std::min<std::size_t>(max_blocks,1+(count-1)/threads),threads,0,w.stream.get()>>>(
        count,width,n,w.current.get(),w.previous.get());
    check_cuda(cudaGetLastError(),"initialize scalar scratch vectors");
    check_cuda(cudaMemsetAsync(w.products.get(),0,static_cast<std::size_t>(orders)*projections*sizeof(double),
        w.stream.get()),"clear scalar trial moments");
  }

  double scalar_trial(const ScalarChoice& c,const SparseMatrix& matrix,int n,int probes,
      int orders,int projections,Workspace& w,ScalarGraph* graph=nullptr)
  {
    const auto q=w.stream.get();
    const int blocks=scalar_blocks(c,matrix,n),lanes=projections>1?c.width:1;
    reset_scalar_trial(n,c.width,orders,projections,w);
    const auto start=w.tuning_events.at(0),stop=w.tuning_events.at(1);
    const auto warm_start=w.tuning_events.at(2),warm_stop=w.tuning_events.at(3);
    check_cuda(cudaEventRecord(warm_start,q),"start scalar trial warmup");
    if(graph)graph->launch(q);
    else {
      auto* current=w.current.get();auto* previous=w.previous.get();
      for(int step=0;step<2;++step) {
        launch_scalar(c,matrix,n,probes,false,projections>1,current,previous,w.partial.get(),q);
        std::swap(current,previous);
      }
    }
    check_cuda(cudaEventRecord(warm_stop,q),"stop scalar trial warmup");
    reset_scalar_trial(n,c.width,orders,projections,w);
    check_cuda(cudaEventRecord(start,q),"start steady scalar trial");
    if(graph)graph->launch(q);
    else {
      auto* current=w.current.get();auto* previous=w.previous.get();
      for(int step=0;step<steps_per_reduction;++step) {
        launch_scalar(c,matrix,n,probes,false,projections>1,current,previous,
            w.partial.get()+step*blocks*lanes,q);
        std::swap(current,previous);
      }
    }
    reduce_products<<<dim3(steps_per_reduction,std::min(probes,projections)),threads,0,q>>>(
        w.partial.get(),blocks,2,orders,0,projections,probes,lanes,w.products.get());
    check_cuda(cudaGetLastError(),"reduce scalar trial moments");
    check_cuda(cudaEventRecord(stop,q),"stop steady scalar trial");
    check_cuda(cudaEventSynchronize(stop),"finish steady scalar trial");
    float ms=0;check_cuda(cudaEventElapsedTime(&ms,start,stop),"time steady scalar trial");
    float warm_ms=0;
    check_cuda(cudaEventElapsedTime(&warm_ms,warm_start,warm_stop),"time scalar trial warmup");
    kpm_profile_add(kpm::ScalarTuneDevice,(ms+warm_ms)*0.001);
    const int trial_kernels=graph?2*steps_per_reduction+3:steps_per_reduction+5;
    kpm_profile_count(kpm::Launches,trial_kernels);
    kpm_profile_count(kpm::ScalarTrialKernels,trial_kernels);
    return ms;
  }


  bool scalar_sample_key(const ScalarSample& sample,const ScalarChoice& c,int n,int probes,bool separate)
  {
    return sample.n==n && sample.nnz==c.nnz && sample.orders==c.orders && sample.layout==c.layout && sample.width==c.width &&
        sample.kernel==c.kernel && sample.grid==c.grid && sample.probes==probes && sample.separate==separate;
  }
  void remember_scalar_sample(const ScalarChoice& c,int n,int probes,bool separate,double ms,Workspace& w)
  {
    auto found=std::find_if(w.scalar_samples.begin(),w.scalar_samples.end(),
        [&](const ScalarSample& sample){return scalar_sample_key(sample,c,n,probes,separate);});
    if(found!=w.scalar_samples.end()){found->milliseconds=ms;return;}
    if(w.scalar_samples.size()==512)w.scalar_samples.erase(w.scalar_samples.begin());
    w.scalar_samples.push_back({n,c.nnz,c.orders,c.layout,c.width,c.kernel,c.grid,probes,separate,ms});
  }
  double scalar_measure(const ScalarChoice& c,const SparseMatrix& matrix,int n,int probes,
      int orders,int projections,Workspace& w)
  {
    const auto found=std::find_if(w.scalar_samples.begin(),w.scalar_samples.end(),
        [&](const ScalarSample& sample){return scalar_sample_key(sample,c,n,probes,projections>1);});
    if(found!=w.scalar_samples.end()){++w.sample_hits;return found->milliseconds;}
    ++w.sample_misses;
    const auto ms=scalar_trial(c,matrix,n,probes,orders,projections,w);
    remember_scalar_sample(c,n,probes,projections>1,ms,w);
    return ms;
  }

  ScalarChoice select_scalar_tail(const ScalarChoice& plan,const SparseMatrix& matrix,int n,int probes,
      int orders,int projections,Workspace& w)
  {
    // All tail selection happens before production starts. Measurements use
    // scratch moment buffers and must never erase prior production batches.
    auto best=plan;best.graph=false;best.graph_checked=true;
    best.width=scalar_tail_width(probes,plan.width);
    best.kernel=scalar_default_kernel(best.width);best.grid=max_blocks;
    best.chunk_ms=scalar_measure(best,matrix,n,probes,orders,projections,w);
    for(int width:scalar_widths(plan.width)) {
      if(width<probes)continue;
      auto candidate=plan;candidate.width=width;candidate.graph=false;candidate.graph_checked=true;
      std::vector<int> kernels=scalar_packed(width)?std::vector<int>{scalar_default_kernel(width)}:std::vector<int>{0};
      if(!scalar_packed(width) && matrix.block_size==1) {
        kernels.push_back(2);kernels.push_back(4);
        if(matrix.row_order){kernels.push_back(5);kernels.push_back(6);}
      } else if(!scalar_packed(width)) {
        const auto shared=static_cast<std::size_t>(matrix.block_size)*width*sizeof(cuDoubleComplex)+
            (threads/warp_size)*(width+1)*sizeof(double2);
        if(width>=4 && shared<=matrix.shared_limit)kernels.push_back(1);
      }
      std::vector<int> grids{max_blocks};
      for(int grid:{std::min(max_blocks,w.properties.multiProcessorCount*2),
                    std::min(max_blocks,w.properties.multiProcessorCount*4)})
        if(std::find(grids.begin(),grids.end(),grid)==grids.end())grids.push_back(grid);
      for(int kernel:kernels)for(int grid:grids) {
        candidate.kernel=kernel;candidate.grid=grid;
        candidate.chunk_ms=scalar_measure(candidate,matrix,n,probes,orders,projections,w);
        if(candidate.chunk_ms<best.chunk_ms*0.98)best=candidate;
      }
    }
    std::ostringstream log;log<<"KPM CUDA scalar tail selected: device="<<w.device
        <<" active_RHS="<<probes<<" full_width="<<plan.width<<" tail_width="<<best.width
        <<" layout="<<scalar_layout_name(best.layout)<<" kernel="<<scalar_kernel_name(best.kernel)
        <<" grid="<<best.grid<<" chunk16+reduce_ms="<<best.chunk_ms;
    scalar_note(log.str());return best;
  }

  bool scalar_layout(int layout,const SparseMatrix& base,int n,int nnz,const int* rows,const int* columns,
      const void* values,const double* diagonal,const int* mr,const int* mc,const int* me,
      bool pattern_valid,Workspace& w,SparseMatrix& matrix,double& preparation_ms,std::string* rejection=nullptr)
  {
    preparation_ms=0;
    if(layout==0){matrix=base;return true;}
    struct PreparationTime {
      double began;double& elapsed;
      ~PreparationTime() {
        elapsed=(kpm_wall_seconds()-began)*1000;
        kpm_profile_add(kpm::ScalarLayoutHost,elapsed*0.001);
      }
    } preparation{kpm_wall_seconds(),preparation_ms};
    (void)preparation; // Lifetime guard: records elapsed time on every exit.
    const auto q=w.stream.get();
    std::size_t free_bytes,total_bytes;check_cuda(cudaMemGetInfo(&free_bytes,&total_bytes),"inspect alternate layout memory");
    const auto reclaim=w.alternate_values.capacity()*sizeof(cuDoubleComplex)+
        (w.alternate_rows.capacity()+w.alternate_columns.capacity())*sizeof(int);
    const auto budget=std::min<std::size_t>(512u*1024u*1024u,(free_bytes+reclaim)/8);
    const auto effective=static_cast<std::size_t>(nnz)*(mr?2:1);
    // Bound conversion and device buffers before allocating a candidate.
    const auto needed=layout==1?effective*(sizeof(cuDoubleComplex)+sizeof(int))+
        (static_cast<std::size_t>(n)+1)*sizeof(int):2*(effective+n)*sizeof(cuDoubleComplex)+
        (static_cast<std::size_t>(n)+1+2*effective)*sizeof(int);
    if(needed>budget) {
      if(rejection)*rejection="bounded layout workspace (estimated "+std::to_string(needed)+" bytes, budget "+std::to_string(budget)+")";
      return false;
    }
    bool success=false;
    try {
      if(layout==1) {
        if(!mr || effective>=static_cast<std::size_t>(std::numeric_limits<int>::max())) {
          if(rejection)*rejection="no Hermitian mirror or CSR index limit";
          return false;
        }
        std::vector<int> full_rows(static_cast<std::size_t>(n)+1,1);
        for(int row=0;row<n;++row)
          full_rows[row+1]=full_rows[row]+rows[row+1]-rows[row]+mr[row+1]-mr[row];
        w.alternate_rows.reserve(full_rows.size());w.alternate_columns.reserve(effective);w.alternate_values.reserve(effective);
        w.alternate_rows.upload(full_rows.data(),full_rows.size(),q);
        expand_scalar_csr<<<std::min(max_blocks,1+(n-1)/threads),threads,0,q>>>(
            base,n,w.alternate_rows.get(),w.alternate_columns.get(),w.alternate_values.get());
        check_cuda(cudaGetLastError(),"expand full scalar CSR");
        kpm_profile_count(kpm::Launches,1);
        // full_rows is host staging storage; keep it alive until H2D and the
        // dependent conversion have completed, including on pageable hosts.
        check_cuda(cudaStreamSynchronize(q),"finish full CSR conversion");
        matrix={w.alternate_rows.get(),w.alternate_columns.get(),w.alternate_values.get(),w.diagonal.get(),
            nullptr,nullptr,nullptr,1,static_cast<int>(effective),w.properties.sharedMemPerBlock,base.row_order};
      } else {
        const bool cached=pattern_valid && w.alternate_block==layout && !w.alternate_host_rows.empty();
        auto packed=pack_blocks(n,layout,nnz,rows,columns,values,diagonal,mr,mc,me,
            cached?&w.alternate_host_rows:nullptr,cached?&w.alternate_host_columns:nullptr,rejection);
        if(packed.rows.empty())return false;
        w.alternate_rows.reserve(packed.rows.size());w.alternate_columns.reserve(packed.columns.size());
        w.alternate_values.reserve(packed.values.size());
        w.alternate_rows.upload(packed.rows.data(),packed.rows.size(),q);
        w.alternate_columns.upload(packed.columns.data(),packed.columns.size(),q);
        w.alternate_values.upload(packed.values.data(),packed.values.size(),q);
        matrix={w.alternate_rows.get(),w.alternate_columns.get(),w.alternate_values.get(),nullptr,
            nullptr,nullptr,nullptr,layout,nnz,w.properties.sharedMemPerBlock,nullptr};
        check_cuda(cudaStreamSynchronize(q),"finish BSR trial upload");
        w.alternate_host_rows=std::move(packed.rows);w.alternate_host_columns=std::move(packed.columns);
      }
      check_cuda(cudaStreamSynchronize(q),"finish alternate scalar layout");
      w.alternate_block=layout;success=true;
    } catch(const std::bad_alloc&) {
      if(rejection)*rejection="host allocation unavailable";
      w.alternate_block=0;w.alternate_host_rows.clear();w.alternate_host_columns.clear();
    } catch(const CudaError& error) {
      if(error.status!=cudaErrorMemoryAllocation)throw;
      if(rejection)*rejection="GPU allocation unavailable";
      cudaGetLastError();w.alternate_rows.reserve(0);w.alternate_columns.reserve(0);w.alternate_values.reserve(0);
      w.alternate_block=0;w.alternate_host_rows.clear();w.alternate_host_columns.clear();
    }
    return success;
  }


  std::vector<double> scalar_trial_products(int orders,int projections,Workspace& w)
  {
    constexpr int checked=2*steps_per_reduction+3;
    std::vector<double> result(static_cast<std::size_t>(checked)*projections);
    check_cuda(cudaMemcpy2DAsync(result.data(),checked*sizeof(double),w.products.get(),static_cast<std::size_t>(orders)*sizeof(double),
        checked*sizeof(double),projections,cudaMemcpyDeviceToHost,w.stream.get()),"copy scratch validation moments");
    check_cuda(cudaStreamSynchronize(w.stream.get()),"finish scratch validation");
    return result;
  }

  bool validate_scalar_choice(const ScalarChoice& c,const SparseMatrix& matrix,int n,int total,
      int orders,int projections,const std::vector<double>& reference,Workspace& w,double& error)
  {
    kpm::PhaseTimer validation(kpm::ScalarValidation);(void)validation;
    const int probes=std::min(total,c.width);
    scalar_trial(c,matrix,n,probes,orders,projections,w);
    const auto products=scalar_trial_products(orders,projections,w);
    error=0;
    for(int p=0;p<projections;++p) {
      const int count=p<probes?1+(probes-1-p)/projections:0;
      for(std::size_t m=0;m<reference.size();++m) {
        const double expected=reference[m]*count,actual=products[static_cast<std::size_t>(p)*reference.size()+m];
        if(!std::isfinite(actual))return false;
        error=std::max(error,std::abs(actual-expected)/std::max(1.0,std::abs(expected)));
      }
    }
    return error<=1e-8;
  }

  ScalarChoice select_scalar_plan(const SparseMatrix& base,int n,int nnz,int total,int projections,
      int orders,int cap,int requested,const int* rows,const int* columns,const void* values,const double* diagonal,
      const int* mr,const int* mc,const int* me,bool pattern_valid,Workspace& w,SparseMatrix& selected)
  {
    const auto key=[&](const ScalarChoice& c){return c.n==n && c.nnz==nnz && c.total==total &&
        c.projections==projections && c.orders==orders && c.requested==requested && c.cap==cap &&
        c.mirror==(mr!=nullptr) && c.sorted==(base.row_order!=nullptr);};
    auto found=std::find_if(w.scalar_choices.begin(),w.scalar_choices.end(),key);
    if(found!=w.scalar_choices.end()) {
      double prepare=0;
      if(scalar_layout(found->layout,base,n,nnz,rows,columns,values,diagonal,mr,mc,me,
          pattern_valid,w,selected,prepare))return *found;
      w.scalar_choices.erase(found);
    }
    kpm::PhaseTimer tuning(kpm::GpuTune);(void)tuning;
    const auto started=kpm_wall_seconds();
    const auto prior_hits=w.sample_hits,prior_misses=w.sample_misses;
    ScalarChoice baseline;
    baseline.n=n;baseline.nnz=nnz;baseline.total=total;baseline.projections=projections;
    baseline.orders=orders;baseline.requested=requested;baseline.cap=cap;baseline.mirror=mr!=nullptr;baseline.sorted=base.row_order!=nullptr;
    baseline.width=1;while(baseline.width<std::min(total,32) && baseline.width<cap)baseline.width*=2;
    // The scratch RHS differ by a global sign, so their quadratic products
    // must equal the independent one-RHS reference (per-projector counts).
    auto reference_choice=baseline;reference_choice.width=1;reference_choice.kernel=0;
    scalar_trial(reference_choice,base,n,1,orders,1,w);
    const auto reference=scalar_trial_products(orders,1,w);
    ScalarChoice winner=baseline;
    const auto task_cost=[&](const ScalarChoice& c,const SparseMatrix& matrix,double prepare){
      const int full=total/c.width,remaining=total%c.width;
      double chunk_cost=full*c.chunk_ms;
      if(remaining) {
        if(full==0)chunk_cost=c.chunk_ms; // Measured with exactly 'total' active RHS.
        else {
          auto tail=c;tail.width=scalar_tail_width(remaining,c.width);
          tail.kernel=scalar_default_kernel(tail.width);tail.grid=max_blocks;
          chunk_cost+=scalar_measure(tail,matrix,n,remaining,orders,projections,w);
        }
      }
      return chunk_cost*(orders/2.0)/steps_per_reduction+prepare;
    };
    baseline.chunk_ms=scalar_measure(baseline,base,n,std::min(total,baseline.width),orders,projections,w);
    winner=baseline;
    const double baseline_cost=task_cost(baseline,base,0);
    double best_cost=baseline_cost;
    std::vector<int> layouts{0};
    if(mr)layouts.push_back(1);
    if(requested>1) {
      // Only divisors of the atom basis, so a block never crosses atoms.
      for(int size:{requested,requested/2,5,2})
        if(size>1 && requested%size==0 && n%size==0 &&
            std::find(layouts.begin(),layouts.end(),size)==layouts.end())layouts.push_back(size);
    }
    for(int layout:layouts) {
      SparseMatrix matrix=base;double prepare=0;std::string rejection;
      if(!scalar_layout(layout,base,n,nnz,rows,columns,values,diagonal,mr,mc,me,pattern_valid,w,matrix,prepare,&rejection)) {
        scalar_note("KPM CUDA scalar trial: device="+std::to_string(w.device)+" layout="+scalar_layout_name(layout)+
            " skipped ("+rejection+"); prepare_ms="+std::to_string(prepare));continue;
      }
      std::vector<std::pair<double,ScalarChoice>> coarse;
      std::ostringstream width_times;width_times<<std::fixed<<std::setprecision(4);
      for(int width:scalar_widths(cap)) {
        // Keep narrow candidates for genuinely small workloads; avoid wasting
        // expensive trials on one/two RHS when many vectors are available.
        if(width<4 && total>=4 && cap>=4)continue;
        ScalarChoice c=baseline;c.layout=layout;c.width=width;c.kernel=scalar_default_kernel(width);
        c.chunk_ms=scalar_measure(c,matrix,n,std::min(total,width),orders,projections,w);
        // Screen every width at both the baseline grid and the SM-scaled
        // grid before pruning. Packed widths can reverse rank at grid 432.
        auto seeded=c;seeded.grid=std::min(max_blocks,w.properties.multiProcessorCount*4);
        if(seeded.grid!=c.grid) {
          seeded.chunk_ms=scalar_measure(seeded,matrix,n,std::min(total,width),orders,projections,w);
          if(task_cost(seeded,matrix,prepare)<task_cost(c,matrix,prepare)*0.98)c=seeded;
        }
        coarse.emplace_back(task_cost(c,matrix,prepare),c);
        width_times<<(coarse.size()>1?",":"")<<width<<":"<<c.chunk_ms;
      }
      std::stable_sort(coarse.begin(),coarse.end(),
          [](const std::pair<double,ScalarChoice>& a,const std::pair<double,ScalarChoice>& b){return a.first<b.first;});
      ScalarChoice layout_best=coarse.front().second;
      double layout_cost=coarse.front().first;
      // Refine the two leaders, plus a third within 8%, after multi-grid
      // screening rather than pruning widths using grid 512 alone.
      int refine=std::min<int>(2,coarse.size());
      if(coarse.size()>2 && coarse[2].first<=coarse.front().first*1.08)refine=3;
      for(int width_index=0;width_index<refine;++width_index) {
        auto c=coarse[width_index].second;
        std::vector<int> kernels=scalar_packed(c.width)?std::vector<int>{scalar_default_kernel(c.width)}:std::vector<int>{0};
        if(!scalar_packed(c.width)) {
          if(matrix.block_size>1) {
            const auto shared=static_cast<std::size_t>(matrix.block_size)*c.width*sizeof(cuDoubleComplex)+
                (threads/warp_size)*(c.width+1)*sizeof(double2);
            if(c.width>=4 && shared<=matrix.shared_limit)kernels.push_back(1);
          } else {
            kernels.push_back(2);kernels.push_back(4);
            if(matrix.row_order){kernels.push_back(5);kernels.push_back(6);}
          }
        }
        std::vector<int> grids{max_blocks};
        for(int grid:{std::min(max_blocks,w.properties.multiProcessorCount*2),
                      std::min(max_blocks,w.properties.multiProcessorCount*4)})
          if(std::find(grids.begin(),grids.end(),grid)==grids.end())grids.push_back(grid);
        for(int kernel:kernels)for(int grid:grids) {
          if(kernel==c.kernel && grid==c.grid)continue; // Already measured above.
          auto trial=c;trial.kernel=kernel;trial.grid=grid;
          trial.chunk_ms=scalar_measure(trial,matrix,n,std::min(total,trial.width),orders,projections,w);
          const double cost=task_cost(trial,matrix,prepare);
          if(cost<layout_cost*0.98){layout_cost=cost;layout_best=trial;}
        }
      }
      double validation_error=0;
      if(!validate_scalar_choice(layout_best,matrix,n,total,orders,projections,reference,w,validation_error)) {
        scalar_note("KPM CUDA scalar trial: layout="+scalar_layout_name(layout)+
            " rejected by scratch moment validation; baseline retained");
        continue;
      }
      std::ostringstream log;log<<std::fixed<<std::setprecision(4)
          <<"KPM CUDA scalar trial: device="<<w.device<<" n="<<n<<" RHS="<<total
          <<" layout="<<scalar_layout_name(layout)<<" width="<<layout_best.width
          <<" kernel="<<scalar_kernel_name(layout_best.kernel)<<" grid="<<layout_best.grid
          <<" chunk16+reduce_ms="<<layout_best.chunk_ms<<" prepare_ms="<<prepare
          <<" estimated_task_s="<<layout_cost*0.001<<" seed_width_chunk_ms={"<<width_times.str()<<"}"<<std::scientific<<" validation_rel_error="<<validation_error;
      scalar_note(log.str());
      if(layout_cost<best_cost*0.97){best_cost=layout_cost;winner=layout_best;}
    }
    double final_prepare=0;
    if(!scalar_layout(winner.layout,base,n,nnz,rows,columns,values,diagonal,mr,mc,me,pattern_valid,w,selected,final_prepare)) {
      winner=baseline;selected=base;best_cost=baseline_cost;
    }
    if(w.scalar_choices.size()==8)w.scalar_choices.erase(w.scalar_choices.begin());
    w.scalar_choices.push_back(winner);
    std::ostringstream log;log<<std::fixed<<std::setprecision(4)
        <<"KPM CUDA scalar selected: device="<<w.device<<" n="<<n<<" nnz="<<nnz<<" RHS="<<total
        <<" input_mirror="<<(mr?"yes":"no")<<" requested_block="<<requested<<" width_cap="<<cap
        <<" layout="<<scalar_layout_name(winner.layout)<<" mirror="<<(selected.mirror_rows?"yes":"no")
        <<" width="<<winner.width<<" kernel="<<scalar_kernel_name(winner.kernel)<<" grid="<<winner.grid
        <<" baseline_chunk16+reduce_ms="<<baseline.chunk_ms<<" baseline_estimated_s="<<baseline_cost*0.001<<" selected_estimated_s="<<best_cost*0.001
        <<" search_wall_s="<<kpm_wall_seconds()-started
        <<" reused_chunks="<<w.sample_hits-prior_hits<<" measured_chunks="<<w.sample_misses-prior_misses
        <<" (tail-aware estimates, not full A/B solves)";
    scalar_note(log.str());
    return winner;
  }


  void select_scalar_graph(ScalarChoice& c,const SparseMatrix& matrix,int n,int total,
      int orders,int projections,Workspace& w)
  {
    if(orders<512 || c.graph_checked)return;
    c.graph_checked=true;
    const auto remember_graph=[&] {
      for(auto& prior:w.scalar_choices)
        if(prior.n==c.n && prior.nnz==c.nnz && prior.total==c.total && prior.orders==c.orders &&
            prior.projections==c.projections && prior.requested==c.requested && prior.cap==c.cap &&
            prior.mirror==c.mirror && prior.sorted==c.sorted && prior.layout==c.layout &&
            prior.width==c.width && prior.kernel==c.kernel && prior.grid==c.grid) {
          prior.graph=c.graph;prior.graph_checked=true;break;
        }
    };
    kpm::PhaseTimer graph_tuning(kpm::GpuTune);(void)graph_tuning;
    const auto began=kpm_wall_seconds();
    ScalarGraph graph;
    const int probes=std::min(total,c.width);
    const bool built=graph.build(c,matrix,n,probes,projections>1,w);
    const double build=kpm_wall_seconds()-began;
    kpm_profile_add(kpm::ScalarGraphBuild,build);
    if(!built) {
      scalar_note("KPM CUDA scalar graph: device="+std::to_string(w.device)+" capture unavailable; using ordinary launches");
      remember_graph();return;
    }
    const double plain1=scalar_trial(c,matrix,n,probes,orders,projections,w);
    const double graph1=scalar_trial(c,matrix,n,probes,orders,projections,w,&graph);
    const double plain2=scalar_trial(c,matrix,n,probes,orders,projections,w);
    const auto ordinary_products=scalar_trial_products(orders,projections,w);
    const double graph2=scalar_trial(c,matrix,n,probes,orders,projections,w,&graph);
    const auto graph_products=scalar_trial_products(orders,projections,w);
    double validation_error=0;
    for(std::size_t i=0;i<graph_products.size();++i) {
      if(!std::isfinite(graph_products[i])) { validation_error=std::numeric_limits<double>::infinity();break; }
      validation_error=std::max(validation_error,std::abs(graph_products[i]-ordinary_products[i])/
          std::max(1.0,std::abs(ordinary_products[i])));
    }
    const double plain=std::min(plain1,plain2),captured=std::min(graph1,graph2);
    const int chunks=(orders/2-1)/steps_per_reduction;
    c.graph=validation_error<=1e-10 && captured<plain*0.97 && (plain-captured)*chunks>2*build*1000;
    std::ostringstream log;log<<std::fixed<<std::setprecision(4)
        <<"KPM CUDA scalar graph trial: device="<<w.device<<" width="<<c.width<<" probes="<<probes
        <<" plain_chunk16+reduce_ms="<<plain<<" graph_chunk16+reduce_ms="<<captured
        <<" build_ms="<<build*1000<<" validation_rel_error="<<std::scientific<<validation_error
        <<" selected="<<(c.graph?"graph":"ordinary")
        <<" (requires >=3% gain and build-cost amortization; decision cached)";
    scalar_note(log.str());remember_graph();
  }

  void compute_scalar_batch(const ScalarChoice& choice,const SparseMatrix& matrix,int n,int probes,
      int orders,int first_probe,int projections,Workspace& w)
  {
    const auto q=w.stream.get();
    const int steps=orders/2,blocks=scalar_blocks(choice,matrix,n),lanes=projections>1?choice.width:1;
    ScalarGraph graph;bool use_graph=false;
    if(choice.graph) {
      const auto began=kpm_wall_seconds();
      // After T1 the two vector pointers are swapped. Sixteen graph steps
      // return to that same orientation; short tails remain ordinary launches.
      use_graph=graph.build(choice,matrix,n,probes,projections>1,w,true);
      kpm_profile_add(kpm::ScalarGraphBuild,kpm_wall_seconds()-began);
      if(!use_graph)scalar_note("KPM CUDA scalar graph: production capture failed; ordinary launch fallback");
    }
    kpm::CudaTimeline timing(q,w.scalar_events);
    auto* current=w.current.get();auto* previous=w.previous.get();
    int graph_chunks=0;
    for(int first=1;first<=steps;) {
      const int count=first==1?1:std::min(steps_per_reduction,steps-first+1);
      timing.begin(kpm::ScalarRecurrence);
      if(use_graph && first>1 && count==steps_per_reduction) {
        graph.launch(q);++graph_chunks; // Even step count preserves pointers.
      } else for(int slot=0;slot<count;++slot) {
        launch_scalar(choice,matrix,n,probes,first==1 && slot==0,projections>1,current,previous,
            w.partial.get()+slot*blocks*lanes,q);
        std::swap(current,previous);
      }
      timing.end();
      timing.begin(kpm::ScalarReduction);
      reduce_products<<<dim3(count,std::min(probes,projections)),threads,0,q>>>(
          w.partial.get(),blocks,first,orders,first_probe,projections,probes,lanes,w.products.get());
      check_cuda(cudaGetLastError(),"reduce production scalar moments");
      timing.end();first+=count;
      kpm_profile_count(kpm::Launches,count+1); // Count actual graph kernel nodes, not just replay API calls.
    }
    timing.collect();
    w.last_times.recurrence+=timing.seconds(kpm::ScalarRecurrence);
    w.last_times.reduction+=timing.seconds(kpm::ScalarReduction);
    if(choice.n>0)remember_scalar_sample(choice,n,probes,projections>1,
        (timing.seconds(kpm::ScalarRecurrence)+timing.seconds(kpm::ScalarReduction))*1000*
            steps_per_reduction/steps,w);
    if(choice.kernel==1)kpm_profile_count(kpm::BsrTiledBatches,1);
    if(choice.kernel==2 || choice.kernel==4 || choice.kernel==6)kpm_profile_count(kpm::CsrCooperativeBatches,1);
    if(choice.kernel==5 || choice.kernel==6)kpm_profile_count(kpm::CsrSortedBatches,1);
    std::ostringstream log;log<<"KPM CUDA scalar batch: device="<<w.device<<" n="<<n<<" first_RHS="<<first_probe
        <<" probes="<<probes<<" width="<<choice.width<<" layout="<<scalar_layout_name(choice.layout)
        <<" mirror="<<(matrix.mirror_rows?"yes":"no")<<" kernel="<<scalar_kernel_name(choice.kernel)
        <<" grid="<<blocks<<" graph_chunks="<<graph_chunks
        <<std::fixed<<std::setprecision(6)<<" recurrence_s="<<timing.seconds(kpm::ScalarRecurrence)
        <<" reduction_s="<<timing.seconds(kpm::ScalarReduction);
    scalar_note(log.str());
  }


  ScalarChoice select_small_scalar_plan(ScalarChoice c,const SparseMatrix& matrix,int n,int nnz,
      int total,int orders,int projections,int requested,Workspace& w)
  {
    c.n=n;c.nnz=nnz;c.total=total;c.orders=orders;c.projections=projections;c.requested=requested;
    c.cap=c.width;c.mirror=matrix.mirror_rows!=nullptr;c.sorted=matrix.row_order!=nullptr;
    const auto found=std::find_if(w.scalar_choices.begin(),w.scalar_choices.end(),[&](const ScalarChoice& p){
      return p.n==c.n && p.nnz==c.nnz && p.total==c.total && p.orders==c.orders &&
          p.projections==c.projections && p.requested==c.requested && p.cap==c.cap &&
          p.mirror==c.mirror && p.sorted==c.sorted;
    });
    if(found!=w.scalar_choices.end())return *found;
    kpm::PhaseTimer tuning(kpm::GpuTune);(void)tuning;
    c.chunk_ms=scalar_measure(c,matrix,n,std::min(total,c.width),orders,projections,w);
    std::vector<int> kernels{0};
    if(matrix.block_size>1) {
      const auto shared=static_cast<std::size_t>(matrix.block_size)*c.width*sizeof(cuDoubleComplex)+
          (threads/warp_size)*(c.width+1)*sizeof(double2);
      if(c.width>=4 && shared<=matrix.shared_limit)kernels.push_back(1);
    } else {
      kernels.push_back(2);kernels.push_back(4);
      if(matrix.row_order){kernels.push_back(5);kernels.push_back(6);}
    }
    for(int kernel:kernels) {
      if(!kernel)continue;
      auto trial=c;trial.kernel=kernel;
      trial.chunk_ms=scalar_measure(trial,matrix,n,std::min(total,c.width),orders,projections,w);
      if(trial.chunk_ms<c.chunk_ms*0.97)c=trial;
    }
    if(w.scalar_choices.size()==8)w.scalar_choices.erase(w.scalar_choices.begin());
    w.scalar_choices.push_back(c);
    std::ostringstream log;log<<"KPM CUDA scalar small/short selection: device="<<w.device
        <<" n="<<n<<" RHS="<<total<<" width="<<c.width<<" kernel="<<scalar_kernel_name(c.kernel)
        <<" chunk16+reduce_ms="<<c.chunk_ms;
    scalar_note(log.str());return c;
  }

  void compute_moments(int n, int nnz, const int* rows, const int* columns, const void* values,
      const double* diagonal, const int* mirror_rows, const int* mirror_columns,
      const int* mirror_entries, int num_moments, int num_probes, int projections, const std::int64_t* initial_seeds,
      double* moments, int groups, const int* group, const void* phase, int orbitals_per_atom,
      double trace_weight, int color_period, const int* color, int block_size, bool reuse_operator, int probe_offset = 0, std::uint64_t epoch = 0,
      const DynamicGpuProfile* calibrated = nullptr)
  {
    kpm::PhaseTimer whole(kpm::GpuWork);(void)whole;
    kpm::PhaseTimer setup(kpm::GpuSetup);(void)setup;
    auto& work = get_workspace();
    work.last_times=DeviceWorkTimes{};
    const auto queue = work.stream.get();
    const bool resident = reuse_operator && work.operator_ready && work.operator_epoch == epoch && work.operator_n == n &&
        work.operator_nnz == nnz && work.operator_block_size == block_size;
    const auto equal_pattern = [](const std::vector<int>& saved, const int* data, std::size_t count)
    {
      return saved.size() == count && (count == 0 || std::equal(saved.begin(),saved.end(),data));
    };
    const bool pattern_match = !resident && work.pattern_n == n && work.pattern_block_size == block_size &&
        work.pattern_mirror == (mirror_rows != nullptr) &&
        equal_pattern(work.pattern_rows,rows,static_cast<std::size_t>(n)+1) &&
        equal_pattern(work.pattern_columns,columns,nnz) &&
        equal_pattern(work.pattern_mirror_rows,mirror_rows,mirror_rows?static_cast<std::size_t>(n)+1:0) &&
        equal_pattern(work.pattern_mirror_columns,mirror_columns,mirror_rows?nnz:0) &&
        equal_pattern(work.pattern_mirror_entries,mirror_entries,mirror_rows?nnz:0);
    if(!resident && !pattern_match) {
      if(!work.scalar_samples.empty() || !work.scalar_choices.empty())
        scalar_note("KPM CUDA scalar tuning cache reset: device="+std::to_string(work.device)+
            " (CSR pattern changed or no bounded symbolic snapshot)");
      work.scalar_samples.clear();work.scalar_choices.clear();
    }
    BlockCsr local_bsr;
    const BlockCsr* bsr=&local_bsr;
    if (!resident)
    {
      work.operator_ready = false;
      const auto pack=[&] {if(n>=16384 && num_moments>=512)return BlockCsr{};return pack_blocks(n,block_size,nnz,rows,columns,values,diagonal,
          mirror_rows,mirror_columns,mirror_entries,
          pattern_match && !work.pattern_bsr_rows.empty()?&work.pattern_bsr_rows:nullptr,
          pattern_match && !work.pattern_bsr_rows.empty()?&work.pattern_bsr_columns:nullptr);};
      local_bsr=pack();
    }
    const bool use_blocks = resident ? work.operator_blocks : !bsr->rows.empty();
    const auto row_count = resident ? work.operator_rows :
        (use_blocks ? bsr->rows.size() : static_cast<std::size_t>(n) + 1);
    const auto column_count = resident ? work.operator_columns :
        (use_blocks ? bsr->columns.size() : static_cast<std::size_t>(nnz));
    const auto value_count = resident ? work.operator_values :
        (use_blocks ? bsr->values.size() : static_cast<std::size_t>(nnz));

    if (resident) kpm_profile_count(kpm::GpuOperatorReuses, 1);
    else if (use_blocks)
    {
      kpm_profile_count(kpm::BsrStoredEntries, value_count);
      kpm_profile_count(kpm::BsrLogicalEntries, static_cast<long long>(nnz) * (mirror_rows ? 2 : 1) + n);
    }
    const std::size_t diagonal_count = use_blocks ? 0 : n;
    const std::size_t mirror_size = !use_blocks && mirror_rows ? nnz : 0;
    const std::size_t mirror_row_count = mirror_size > 0 ? row_count : 0;
    const std::size_t projected_rows = groups < 0 ? projections : (groups > 0 ? n : 0);
    const int atoms = n / orbitals_per_atom;
    const auto phase_count = groups > 0 ? static_cast<std::size_t>(atoms) * projections : 0;
    const std::size_t colored_rows = color_period > 1 ? n : 0;
    const int random_size = groups > 0 ? groups : n;
    const int chunks = 1 + (random_size - 1) / rows_per_seed;
    const int total_probes = num_probes * projections;
    const auto moment_count = static_cast<std::size_t>(num_moments) * projections;
    work.rows.reserve(row_count); work.columns.reserve(column_count); work.values.reserve(value_count);
    work.diagonal.reserve(diagonal_count); work.mirror_rows.reserve(mirror_row_count);
    work.mirror_columns.reserve(mirror_size); work.mirror_entries.reserve(mirror_size);
    work.group.reserve(projected_rows); work.phase.reserve(phase_count);
    work.color.reserve(colored_rows); work.products.reserve(moment_count);
    // SELL-sigma's local row-length grouping without padding or a physical
    // basis permutation. All vector/phase/orbital indices stay unchanged.
    std::vector<int> scheduled_rows;
    bool ordered=(resident&&work.operator_sorted) || (pattern_match&&work.pattern_sorted);
    if(!resident) {
      work.operator_sorted=false;
      if(!pattern_match && !use_blocks && n>=16384) {
        const auto degree=[&](int row){
          return rows[row+1]-rows[row]+(mirror_rows?mirror_rows[row+1]-mirror_rows[row]:0);
        };
        int smallest=std::numeric_limits<int>::max(),largest=0;
        for(int row=0;row<n;++row){const int d=degree(row);smallest=std::min(smallest,d);largest=std::max(largest,d);}
        if(largest-smallest>8) {
          scheduled_rows.resize(n);
          for(int row=0;row<n;++row)scheduled_rows[row]=row;
          constexpr int sigma=256;
          for(int first=0;first<n;first+=sigma)
            std::stable_sort(scheduled_rows.begin()+first,scheduled_rows.begin()+std::min(n,first+sigma),
                [&](int a,int b){return degree(a)>degree(b);});
          ordered=true;
        }
      }
    }
    work.row_order.reserve(ordered?n:0);
    const SparseMatrix matrix{work.rows.get(), work.columns.get(), work.values.get(), work.diagonal.get(),
      mirror_size ? work.mirror_rows.get() : nullptr, mirror_size ? work.mirror_columns.get() : nullptr,
      mirror_size ? work.mirror_entries.get() : nullptr, use_blocks ? block_size : 1,
      nnz, work.properties.sharedMemPerBlock, ordered?work.row_order.get():nullptr};

    std::size_t free_device_bytes, total_device_bytes;
    check_cuda(cudaMemGetInfo(&free_device_bytes, &total_device_bytes), "query device memory");
    // Previously allocated scratch is reusable/reclaimable, not unavailable
    // external memory. Without this credit the batch width can halve at every K.
    const auto scratch_bytes=(work.current.capacity()+work.previous.capacity())*sizeof(cuDoubleComplex) +
        work.seeds.capacity()*sizeof(std::uint64_t) + work.partial.capacity()*sizeof(double2) +
        work.fused_products.capacity()*sizeof(double);
    const auto usable_device_bytes=free_device_bytes+scratch_bytes;
    const auto shared_bytes = 2 * static_cast<std::size_t>(n) * sizeof(cuDoubleComplex);
    const auto fused_probe_bytes = static_cast<std::size_t>(num_moments) * sizeof(double) +
        static_cast<std::size_t>(chunks) * sizeof(std::uint64_t);
    const auto fused_budget = std::min<std::size_t>(64u * 1024u * 1024u, usable_device_bytes / 4);
    // One block per probe should not replace a well-occupied streamed
    // multiply with only a handful of blocks for a relatively large matrix.
    const bool enough_probes = total_probes >= std::max(1, work.properties.multiProcessorCount / 2);
    const bool tiny_matrix = value_count <= 8192;
    const bool fused = n <= 1024 && value_count <= 65536 && (tiny_matrix || enough_probes) &&
        shared_bytes + 256 <= work.properties.sharedMemPerBlock &&
        shared_bytes + 256 <= work.properties.sharedMemPerMultiprocessor / 2 &&
        !work.kernel_timeout && fused_probe_bytes <= fused_budget;
    int batch_limit;
    std::size_t max_lanes;
    if (fused)
    {
      const auto target = std::min(total_probes, std::max(32, work.properties.multiProcessorCount * 4));
      batch_limit = static_cast<int>(std::min<std::size_t>(target, fused_budget / fused_probe_bytes));
      max_lanes = batch_limit;
      work.current.reserve(0); work.previous.reserve(0); work.partial.reserve(0);
      work.fused_products.reserve(static_cast<std::size_t>(num_moments) * batch_limit);
      kpm_profile_count(kpm::Fused, 1);
    }
    else
    {
      const auto lane_bytes = 2 * static_cast<std::size_t>(n) * sizeof(cuDoubleComplex) +
          static_cast<std::size_t>(chunks) * sizeof(std::uint64_t) +
          steps_per_reduction * max_blocks * sizeof(double2);
      batch_limit = max_probe_lanes;
      while (batch_limit > 1 &&
          static_cast<std::size_t>(probe_lanes(std::min(total_probes, batch_limit))) > usable_device_bytes / 2 / lane_bytes)
        batch_limit /= 2;
      max_lanes = probe_lanes(std::min(total_probes, batch_limit));
      work.fused_products.reserve(0);
      work.current.reserve(static_cast<std::size_t>(n) * max_lanes);
      work.previous.reserve(static_cast<std::size_t>(n) * max_lanes);
      work.partial.reserve(steps_per_reduction * max_blocks * (projections > 1 ? max_lanes : 1));
      kpm_profile_count(kpm::Streamed, 1);
    }
    work.seeds.reserve(groups < 0 ? 0 : static_cast<std::size_t>(chunks) * max_lanes);
    std::vector<std::uint64_t> seeds(groups < 0 ? 0 : static_cast<std::size_t>(chunks) * max_lanes);
    std::vector<std::uint64_t> states(initial_seeds, initial_seeds + projections);
    auto cycle_seeds = states;
    if (groups >= 0 && probe_offset > 0)
    {
      const auto skipped = static_cast<std::uint64_t>(probe_offset / color_period) * random_size;
      for (int projection=0;projection<projections;++projection)
      {
        cycle_seeds[projection]=jump_random_state(states[projection],skipped);
        states[projection]=cycle_seeds[projection];
        if (probe_offset % color_period)
          states[projection]=jump_random_state(states[projection],random_size);
      }
    }
    const int global_offset=probe_offset * projections;
    setup.stop();

    kpm::CudaTimeline timeline(queue, work.events);
    timeline.begin(kpm::GpuUpload);
    if (!resident)
    {
      // Values always change with K; indices and row schedules can stay resident
      // only after an exact host pattern comparison and matching device layout.
      const bool same_layout = pattern_match && work.operator_n == n &&
          work.operator_blocks == use_blocks && work.operator_rows == row_count &&
          work.operator_columns == column_count;
      if (!same_layout) {
        work.rows.upload(use_blocks ? bsr->rows.data() : rows, row_count, queue);
        work.columns.upload(use_blocks ? bsr->columns.data() : columns, column_count, queue);
      }
      work.values.upload(use_blocks ? static_cast<const void*>(bsr->values.data()) : values, value_count, queue);
      work.diagonal.upload(diagonal, diagonal_count, queue);
      if (!same_layout) {
        work.mirror_rows.upload(mirror_rows, mirror_row_count, queue);
        work.mirror_columns.upload(mirror_columns, mirror_size, queue);
        work.mirror_entries.upload(mirror_entries, mirror_size, queue);
        work.row_order.upload(scheduled_rows.data(),scheduled_rows.size(),queue);
      }
      work.operator_sorted=ordered;
    }
    work.group.upload(group, projected_rows, queue);
    work.phase.upload(phase, phase_count, queue);
    work.color.upload(color, colored_rows, queue);
    timeline.end();
    if (use_blocks && !resident)
    {
      check_cuda(cudaStreamSynchronize(queue), "finish sparse matrix upload");
    }
    if (!resident && !pattern_match)
    {
      // Cap retained host indices, including the BSR layout, at 64 MiB/device.
      const auto integers = static_cast<std::size_t>(n)+1+nnz +
          (mirror_rows?static_cast<std::size_t>(n)+1+2*static_cast<std::size_t>(nnz):0) +
          (use_blocks?bsr->rows.size()+bsr->columns.size():0);
      work.pattern_n=0;
      const auto clear_pattern=[&] {
        std::vector<int>().swap(work.pattern_rows);std::vector<int>().swap(work.pattern_columns);
        std::vector<int>().swap(work.pattern_mirror_rows);std::vector<int>().swap(work.pattern_mirror_columns);
        std::vector<int>().swap(work.pattern_mirror_entries);std::vector<int>().swap(work.pattern_bsr_rows);
        std::vector<int>().swap(work.pattern_bsr_columns);
      };
      clear_pattern();
      if(integers <= (64u*1024u*1024u)/sizeof(int))
      {
        try
        {
          work.pattern_rows.assign(rows,rows+n+1);
          work.pattern_columns.assign(columns,columns+nnz);
          if(mirror_rows) {
            work.pattern_mirror_rows.assign(mirror_rows,mirror_rows+n+1);
            work.pattern_mirror_columns.assign(mirror_columns,mirror_columns+nnz);
            work.pattern_mirror_entries.assign(mirror_entries,mirror_entries+nnz);
          }
          if(use_blocks) {
            work.pattern_bsr_rows=bsr->rows;work.pattern_bsr_columns=bsr->columns;
          }
          work.pattern_n=n;work.pattern_block_size=block_size;
          work.pattern_mirror=mirror_rows!=nullptr;work.pattern_sorted=ordered;
        }
        catch(const std::bad_alloc&) { work.pattern_n=0;clear_pattern(); }
      }
    }
    local_bsr=BlockCsr(); // Do not retain another host H during recurrence.

    const double tune_began=kpm_wall_seconds();
    SparseMatrix execution=matrix;
    ScalarChoice plan;
    plan.width=std::min<int>(32,max_lanes);
    plan.layout=use_blocks?block_size:0;
    if(calibrated) {
      // Queue tasks use a measured CSR kernel without repeating the full
      // layout/graph search for every changing projector/probe tile.
      if(fused || use_blocks)throw std::logic_error("dynamic GPU task requires streamed CSR");
      const auto& cost=calibrated->plan_for(total_probes,static_cast<int>(max_lanes));
      plan.width=cost.width;plan.kernel=cost.kernel;plan.grid=cost.grid;plan.graph=false;
    } else if(!fused && !use_blocks && n>=16384 && num_moments>=512) {
      plan=select_scalar_plan(matrix,n,nnz,total_probes,projections,num_moments,static_cast<int>(max_lanes),
          block_size,rows,columns,values,diagonal,mirror_rows,mirror_columns,mirror_entries,
          resident||pattern_match,work,execution);
      select_scalar_graph(plan,execution,n,total_probes,num_moments,projections,work);
    } else if(!fused && num_moments>=128) {
      plan=select_small_scalar_plan(plan,matrix,n,nnz,total_probes,num_moments,projections,block_size,work);
    }
    if(!fused)batch_limit=plan.width;
    ScalarChoice tail_plan=plan;
    if(!fused && total_probes>plan.width && total_probes%plan.width) {
      if(!calibrated && num_moments>=128) {
        kpm::PhaseTimer tail_tuning(kpm::GpuTune);(void)tail_tuning;
        tail_plan=select_scalar_tail(plan,execution,n,total_probes%plan.width,num_moments,projections,work);
      } else {
        tail_plan.width=scalar_tail_width(total_probes%plan.width,plan.width);
        tail_plan.kernel=scalar_default_kernel(tail_plan.width);tail_plan.grid=max_blocks;tail_plan.graph=false;
      }
    }
    if(!calibrated && !fused && num_moments>=128 && total_probes>plan.width && total_probes%plan.width &&
        (tail_plan.width==20 || tail_plan.width==80)) {
      auto reference=tail_plan;reference.width=1;reference.kernel=0;
      scalar_trial(reference,execution,n,1,num_moments,1,work);
      const auto products=scalar_trial_products(num_moments,1,work);
      double error=0;
      if(!validate_scalar_choice(tail_plan,execution,n,total_probes%plan.width,num_moments,projections,
          products,work,error)) {
        scalar_note("KPM CUDA packed tail rejected by scratch validation; row-kernel fallback");
        tail_plan.width=probe_lanes(std::min(16,total_probes%plan.width));
        tail_plan.kernel=0;tail_plan.grid=max_blocks;tail_plan.graph=false;
      }
    }
    work.last_times.tuning=kpm_wall_seconds()-tune_began;
    kpm_profile_count(execution.block_size>1?kpm::BsrCalls:kpm::CsrCalls,1);
    if(execution.block_size==1 && block_size>1)kpm_profile_count(kpm::BsrFallbacks,1);

    check_cuda(cudaMemsetAsync(work.products.get(), 0, moment_count * sizeof(double), queue), "clear moment sums");

    for (int first_probe = 0; first_probe < total_probes; )
    {
      const int remaining=total_probes-first_probe;
      const auto& batch_plan=(!fused && first_probe>0 && remaining<plan.width)?tail_plan:plan;
      const int probes=std::min(fused?batch_limit:batch_plan.width,remaining);
      const int lanes=fused?probes:batch_plan.width;
      if (groups >= 0)
      {
        kpm::PhaseTimer seed_time(kpm::GpuSeeds);(void)seed_time;
        // Chunk starts follow CPU probe order, including colored-probe cycles.
        for (int lane = 0; lane < probes; ++lane)
        {
          const int probe = first_probe + lane;
          const int projection = probe % projections;
          const bool new_cycle = (probe / projections + probe_offset) % color_period == 0;
          if (new_cycle) cycle_seeds[projection] = states[projection];
          auto lane_state = cycle_seeds[projection];
          for (int chunk = 0; chunk < chunks; ++chunk)
          {
            seeds[static_cast<std::size_t>(chunk) * lanes + lane] = lane_state;
            const int rows_in_chunk = std::min(rows_per_seed, random_size - chunk * rows_per_seed);
            if (rows_in_chunk == rows_per_seed)
              lane_state = advance_chunk(lane_state);
            else
              for (int row = 0; row < rows_in_chunk; ++row) lane_state = next_random_state(lane_state);
          }
          if (new_cycle) states[projection] = lane_state;
        }
        seed_time.stop();
        timeline.begin(kpm::GpuUpload);
        work.seeds.upload(seeds.data(), static_cast<std::size_t>(chunks) * lanes, queue);
        timeline.end();
      }

      timeline.begin(kpm::GpuKernels);
      if (fused)
      {
        fused_probes<<<probes, threads, shared_bytes, queue>>>(matrix, n, probes, num_moments,
            global_offset + first_probe, projections, groups, work.group.get(), work.phase.get(), atoms, orbitals_per_atom,
            work.seeds.get(), work.color.get(), color_period, std::sqrt(trace_weight), work.fused_products.get());
        check_cuda(cudaGetLastError(), "launch fused Chebyshev recurrence");
        const auto blocks = std::min<std::size_t>(max_blocks, 1 + (moment_count - 1) / threads);
        accumulate_fused<<<blocks, threads, 0, queue>>>(work.fused_products.get(), probes, num_moments,
            first_probe, projections, work.products.get());
        check_cuda(cudaGetLastError(), "launch fused moment reduction");
        kpm_profile_count(kpm::Launches, 2);
      }
      else
      {
        kpm::CudaTimeline initialization(queue,work.init_events);
        initialization.begin(kpm::ScalarInit);
        if (groups < 0)
        {
          const auto count = static_cast<std::size_t>(n) * lanes;
          basis_probes<<<1 + (count - 1) / threads, threads, 0, queue>>>(count, lanes, probes, projections,
              global_offset + first_probe, work.group.get(), std::sqrt(trace_weight), work.current.get());
          check_cuda(cudaGetLastError(), "launch exact local basis initialization");
          kpm_profile_count(kpm::Launches, 1);
        }
        else
        {
          const auto seed_count = static_cast<std::size_t>(chunks) * lanes;
          fill_probes<<<1 + (seed_count - 1) / threads, threads, 0, queue>>>(random_size, lanes, probes, seed_count,
              work.seeds.get(), groups > 0 ? work.previous.get() : work.current.get(),
              work.color.get(), color_period, global_offset + first_probe);
          check_cuda(cudaGetLastError(), "launch random probe initialization");
          kpm_profile_count(kpm::Launches, 1);
          if (groups > 0)
          {
            const auto count = projected_rows * lanes;
            project_probes<<<1 + (count - 1) / threads, threads, 0, queue>>>(count, lanes, probes,
                work.group.get(), work.phase.get(), atoms, orbitals_per_atom, projections, first_probe,
                work.previous.get(), work.current.get());
            check_cuda(cudaGetLastError(), "launch Bloch projection");
            kpm_profile_count(kpm::Launches, 1);
          }
        }
        initialization.end();
        initialization.collect();
        compute_scalar_batch(batch_plan,execution,n,probes,num_moments,first_probe,projections,work);
      }
      timeline.end();
      first_probe += probes;
      if (first_probe < total_probes)
        check_cuda(cudaStreamSynchronize(queue), "finish probe batch");
    }

    timeline.begin(kpm::GpuDownload);
    check_cuda(cudaMemcpyAsync(moments, work.products.get(), moment_count * sizeof(double),
        cudaMemcpyDeviceToHost, queue), "copy moment sums to host");
    timeline.end();
    timeline.collect(); // Final wait; never synchronize once per polynomial order.
    work.last_times.kernels=timeline.seconds(kpm::GpuKernels);
    work.last_times.upload=timeline.seconds(kpm::GpuUpload);
    work.last_times.download=timeline.seconds(kpm::GpuDownload);
    work.operator_n = n;
    work.operator_nnz = nnz;
    work.operator_block_size = block_size;
    work.operator_blocks = use_blocks;
    work.operator_rows = row_count;
    work.operator_columns = column_count;
    work.operator_values = value_count;
    work.operator_epoch = epoch;
    work.operator_ready = true;
    for (int projection = 0; projection < projections; ++projection)
      normalize_products(moments + static_cast<std::size_t>(projection) * num_moments,
          num_moments, num_probes, trace_weight);
  }
}

extern "C" void kpm_cuda_release_workspace()
{
  secondary_workers.reset();
  multi_gpu_disabled=false;
  release_workspace();
}

extern "C" int kpm_cuda_device(char* error, int error_size)
{
  int devices = 0;
  const auto status = cudaGetDeviceCount(&devices);
  if (status != cudaSuccess)
  {
    std::snprintf(error, error_size, "KPM CUDA: %s", cudaGetErrorString(status));
    return 4;
  }
  if (devices == 0)
  {
    std::snprintf(error, error_size, "KPM CUDA: no visible NVIDIA GPU.");
    return 4;
  }
  int device = 0;
  cudaDeviceProp properties{};
  auto detail = cudaGetDevice(&device);
  if (detail == cudaSuccess) detail = cudaGetDeviceProperties(&properties, device);
  if (detail != cudaSuccess)
  {
    std::snprintf(error, error_size, "KPM CUDA: cannot inspect current GPU: %s", cudaGetErrorString(detail));
    return 4;
  }
  // Device visibility alone does not prove that this library has a loadable
  // image. Resolve a representative kernel before assembling any Hamiltonian.
  cudaFuncAttributes attributes{};
  detail = cudaFuncGetAttributes(&attributes, fill_probes);
  if (detail != cudaSuccess)
  {
    std::snprintf(error, error_size,
        "KPM CUDA: GPU '%s' (sm_%d%d), kernel image check failed: %s. "
        "Rebuild modules/kpm for this GPU; check the shared CUDA_ARCHS/NVCCFLAGS and the installed libtckpm_core.so.",
        properties.name, properties.major, properties.minor, cudaGetErrorString(detail));
    return 4;
  }
  if (error_size > 0) error[0] = '\0';
  return 0;
}

extern "C" void kpm_cuda_invalidate_operator()
{
  // Do not initialize CUDA just to discard an empty host scope.
  ++operator_epoch;
  if (workspace) workspace->operator_ready = false;
}



namespace {
struct DynamicTile {int p,projections,probe,probes;};
struct DynamicResult {DynamicTile tile;std::vector<double> moments;};
struct DynamicStats {
  int tasks=0,units=0;double wall=0,first=0,last=0;
  DeviceWorkTimes times;
};

void calibrate_dynamic_gpu(DynamicGpuProfile& profile,int n,int nnz,const int* rows,const int* columns,
    const void* values,const double* diagonal,const int* mr,const int* mc,const int* me,
    int orders,int block,bool separate)
{
  const auto began=kpm_wall_seconds();
  kpm::PhaseTimer calibration(kpm::GpuDynamicCalibration);(void)calibration;
  profile.n=n;profile.nnz=nnz;profile.orders=orders;profile.block=block;
  profile.mirror=mr!=nullptr;profile.separate=separate;profile.ready=true;profile.usable=false;profile.costs.clear();
  profile.correction=1;profile.single_correction=1;profile.single_observed=false;profile.overhead=0;
  try {
    auto& w=get_workspace();profile.name=w.properties.name;
    const auto q=w.stream.get();
    // Calibration owns no production seeds or moments. Leave residency invalid
    // so the first real task prepares a complete, correctly tagged operator.
    w.operator_ready=false;w.pattern_n=0;
    w.rows.reserve(static_cast<std::size_t>(n)+1);w.columns.reserve(nnz);w.values.reserve(nnz);
    w.diagonal.reserve(n);w.mirror_rows.reserve(mr?static_cast<std::size_t>(n)+1:0);
    w.mirror_columns.reserve(mr?nnz:0);w.mirror_entries.reserve(mr?nnz:0);
    w.rows.upload(rows,static_cast<std::size_t>(n)+1,q);w.columns.upload(columns,nnz,q);
    w.values.upload(values,nnz,q);w.diagonal.upload(diagonal,n,q);
    w.mirror_rows.upload(mr,mr?static_cast<std::size_t>(n)+1:0,q);
    w.mirror_columns.upload(mc,mr?nnz:0,q);w.mirror_entries.upload(me,mr?nnz:0,q);
    check_cuda(cudaStreamSynchronize(q),"finish dynamic GPU calibration upload");
    SparseMatrix matrix{w.rows.get(),w.columns.get(),w.values.get(),w.diagonal.get(),
        mr?w.mirror_rows.get():nullptr,mr?w.mirror_columns.get():nullptr,mr?w.mirror_entries.get():nullptr,
        1,nnz,w.properties.sharedMemPerBlock,nullptr};
    std::size_t free_bytes,total_bytes;check_cuda(cudaMemGetInfo(&free_bytes,&total_bytes),"inspect calibration workspace");
    const auto lane_bytes=2*static_cast<std::size_t>(n)*sizeof(cuDoubleComplex)+
        steps_per_reduction*max_blocks*sizeof(double2);
    const int cap=static_cast<int>(std::min<std::size_t>(80,free_bytes/4/std::max<std::size_t>(1,lane_bytes)));
    if(cap<1)throw std::runtime_error("insufficient calibration vector memory");
    int maximum=1;
    for(int width:{1,4,16,20,64,80})if(width<=cap)maximum=width;
    w.current.reserve(static_cast<std::size_t>(n)*maximum);
    w.previous.reserve(static_cast<std::size_t>(n)*maximum);
    w.partial.reserve(steps_per_reduction*max_blocks*maximum);
    w.products.reserve(128*(separate?maximum:1));
    std::vector<double> reference;double best_rate=0;
    for(int width:{1,4,16,20,64,80}) {
      if(width>maximum)continue;
      ScalarChoice choice;choice.n=n;choice.nnz=nnz;choice.orders=128;choice.width=width;
      const int projections=separate?width:1;
      double best=std::numeric_limits<double>::infinity();
      int best_kernel=0,best_grid=max_blocks;
      std::vector<int> kernels{scalar_default_kernel(width)};
      if(width>1 && width<=16)kernels.push_back(2);
      std::vector<int> grids{max_blocks};
      const int smaller=std::min(max_blocks,w.properties.multiProcessorCount*4);
      if(smaller!=max_blocks)grids.push_back(smaller);
      for(int kernel:kernels)for(int grid:grids) {
        choice.kernel=kernel;choice.grid=grid;
        const double ms=scalar_trial(choice,matrix,n,width,128,projections,w);
        if(ms<best){best=ms;best_kernel=kernel;best_grid=grid;}
      }
      if(!std::isfinite(best) || best<=0)throw std::runtime_error("invalid calibration timing");
      choice.kernel=best_kernel;choice.grid=best_grid;
      if(width==1) {
        auto baseline=choice;baseline.kernel=0;
        scalar_trial(baseline,matrix,n,1,128,1,w);
        reference=scalar_trial_products(128,1,w);
        if(std::any_of(reference.begin(),reference.end(),[](double value){return !std::isfinite(value);}))
          throw std::runtime_error("non-finite calibration reference");
      }
      double error=0;
      if(!validate_scalar_choice(choice,matrix,n,width,128,projections,reference,w,error))continue;
      if(width>1 && !validate_scalar_choice(choice,matrix,n,width-1,128,projections,reference,w,error))continue;
      const double seconds=std::max(1e-8,best*0.001*((orders-1)/2)/steps_per_reduction);
      profile.costs.push_back({width,best_kernel,best_grid,seconds});
      if(width/seconds>best_rate){best_rate=width/seconds;profile.preferred=width;}
    }
    profile.usable=!profile.costs.empty();profile.reason.clear();
  } catch(const CudaError& error) {
    profile.reason=std::string(error.operation)+": "+cudaGetErrorString(error.status);
    cudaGetLastError();release_workspace();
  } catch(const std::exception& error) {
    profile.reason=error.what();release_workspace();
  }
  // Deferred devices must not retain an unused full H or scratch vectors.
  release_workspace();
  profile.calibration=kpm_wall_seconds()-began;
  std::ostringstream log;log<<std::fixed<<std::setprecision(6)
      <<"KPM multi-GPU calibration: device="<<profile.device<<" name="<<profile.name
      <<" usable="<<profile.usable<<" wall_s="<<profile.calibration;
  if(profile.usable)log<<" single_RHS_s="<<profile.time_for(1)
      <<" preferred_RHS="<<profile.preferred<<" estimated_RHS_per_s="<<profile.rate();
  else log<<" reason="<<profile.reason;
  scalar_note(log.str());
}

double dynamic_makespan(const std::vector<int>& devices,const std::vector<DynamicGpuProfile>& profiles,int units)
{
  double high=profiles[devices.front()].time_for(units),low=0;
  for(int iteration=0;iteration<40;++iteration) {
    const double middle=0.5*(low+high);
    long long capacity=0;
    for(int device:devices)capacity+=profiles[device].capacity(middle,units);
    if(capacity>=units)high=middle;else low=middle;
  }
  return high;
}

struct DynamicQueue {
  std::mutex mutex;
  int projections,probes,chunks,quantum,remaining;
  std::vector<unsigned char> cells;
  std::vector<double> busy_until;
  std::vector<unsigned char> retired;
  bool cancelled=false;
  DynamicQueue(int p,int r,int c,int devices):projections(p),probes(r),chunks(1+(r-1)/(1+(r-1)/c)),
      quantum(1+(r-1)/c),remaining(p*r),cells(static_cast<std::size_t>(p)*chunks,0),busy_until(devices,0),retired(devices,0) {}
  bool free(int p,int first,int count) const {
    for(int c=first;c<first+count;++c)
      if(c>=chunks || c*quantum>=probes || cells[static_cast<std::size_t>(p)*chunks+c])return false;
    return true;
  }
  bool take(int worker,const std::vector<int>& active,std::vector<DynamicGpuProfile>& profiles,int total,DynamicTile& tile)
  {
    std::lock_guard<std::mutex> lock(mutex);(void)lock;
    if(cancelled || remaining==0)return false;
    const double now=kpm_wall_seconds();
    const auto& own=profiles[active[worker]];
    int fastest=worker;double sum=0;
    for(int i=0;i<static_cast<int>(active.size());++i)if(!retired[i]) {
      sum+=profiles[active[i]].rate();
      if(profiles[active[i]].rate()>profiles[active[fastest]].rate())fastest=i;
    }
    // A slow worker may stop taking tasks near the tail. Compare its minimum
    // task with letting the fastest worker finish its current task and drain.
    int allowance=remaining;
    if(worker!=fastest) {
      const auto& fast=profiles[active[fastest]];
      const double fast_finish=std::max(now,busy_until[fastest])+fast.time_for(remaining);
      allowance=own.capacity((fast_finish-now)*0.85,remaining);
      if(allowance<std::min(quantum,remaining)) {
        retired[worker]=1;return false;
      }
    }
    const int quota=std::max(quantum,static_cast<int>(std::ceil(total*own.rate()/std::max(1e-9,sum))));
    const int target=std::min(allowance,quota>2*own.preferred?std::max(quantum,own.preferred):quota);
    // Keep complete projector probe streams together when that fits the grain.
    for(int p=0;p<projections;++p)if(target>=probes && free(p,0,chunks)) {
      int width=1;
      while(p+width<projections && static_cast<long long>(width+1)*probes<=target && free(p+width,0,chunks))++width;
      tile={p,width,0,probes};
      for(int j=p;j<p+width;++j)for(int c=0;c<chunks;++c)cells[static_cast<std::size_t>(j)*chunks+c]=1;
      remaining-=width*probes;busy_until[worker]=now+own.time_for(width*probes);return true;
    }
    for(int p=0;p<projections;++p)for(int c=0;c<chunks;++c)if(free(p,c,1)) {
      int count=1;
      while(c+count<chunks &&
          std::min<long long>(probes,static_cast<long long>(c+count+1)*quantum)-c*quantum<=target &&
          free(p,c+count,1))++count;
      const int length=static_cast<int>(std::min<long long>(probes,static_cast<long long>(c+count)*quantum))-c*quantum;
      int width=1;
      while(p+width<projections && static_cast<long long>(width+1)*length<=target && free(p+width,c,count))++width;
      tile={p,width,c*quantum,length};
      for(int j=p;j<p+width;++j)for(int k=c;k<c+count;++k)cells[static_cast<std::size_t>(j)*chunks+k]=1;
      remaining-=width*length;busy_until[worker]=now+own.time_for(width*length);return true;
    }
    throw std::logic_error("dynamic GPU queue lost unclaimed work");
  }
};
}


namespace {
int dynamic_gpu_moments(int n,int nnz,const int* rows,const int* columns,const void* values,
    const double* diagonal,const int* mr,const int* mc,const int* me,int orders,int probes,int projections,
    const std::int64_t* seeds,double* moments,int groups,const int* group,const void* phase,
    int orbitals,double trace,int period,const int* color,int block,bool reuse,std::uint64_t epoch,
    int visible,int device_limit)
{
  const auto began=kpm_wall_seconds();
  if(!secondary_workers)secondary_workers.reset(new DeviceWorkers);
  auto& pool=*secondary_workers;
  auto& profiles=pool.profiles[projections>1?1:0];
  if(profiles.size()!=static_cast<std::size_t>(visible)) {
    profiles.resize(visible);
    for(int device=0;device<visible;++device)profiles[device].device=device;
  }
  if(probes<=0 || projections<=0 || probes>std::numeric_limits<int>::max()/projections)
    throw std::invalid_argument("invalid dynamic GPU probe/projector domain");
  const int units=probes*projections;
  // Drop the caller's idle numeric workspace before replicating H on workers.
  // Fortran owns its separate scaled host CSR until this function returns.
  release_workspace();
  {
    std::vector<std::future<int>> jobs;std::vector<int> owners;
    jobs.reserve(visible);owners.reserve(visible);
    struct Drain {std::vector<std::future<int>>& jobs;~Drain(){for(auto& f:jobs)if(f.valid())f.wait();}} drain{jobs};(void)drain; // Lifetime guard: wait even during exception unwinding.
    for(int device=0;device<visible;++device) {
      auto& p=profiles[device];
      if(p.ready && p.n==n && p.nnz==nnz && p.orders==orders && p.block==block && p.mirror==(mr!=nullptr) && p.separate==(projections>1))continue;
      try {
        auto& worker=pool.get(device);
        owners.push_back(device);
        jobs.push_back(worker.submit([&,device] {
          calibrate_dynamic_gpu(profiles[device],n,nnz,rows,columns,values,diagonal,mr,mc,me,orders,block,projections>1);
          return 0;
        }));
      } catch(const std::exception& error) {
        p.ready=true;p.usable=false;p.n=n;p.nnz=nnz;p.orders=orders;p.block=block;
        p.mirror=mr!=nullptr;p.separate=projections>1;p.reason=error.what();
        if(owners.size()>jobs.size())owners.pop_back();
      }
    }
    // A worker startup error is local to that device, not a reason to discard
    // healthy accelerators. Read profiles only after every calibration ends.
    for(std::size_t i=0;i<jobs.size();++i) {
      auto& profile=profiles[owners[i]];
      const auto failed=[&](const std::string& reason) {
        profile.n=n;profile.nnz=nnz;profile.orders=orders;profile.block=block;
        profile.mirror=mr!=nullptr;profile.separate=projections>1;
        profile.ready=true;profile.usable=false;profile.reason=reason;
        scalar_note("KPM multi-GPU calibration startup failed: device="+
            std::to_string(owners[i])+" reason="+reason);
      };
      try{jobs[i].get();}
      catch(const CudaError& error){failed(cudaGetErrorString(error.status));}
      catch(const std::exception& error){failed(error.what());}
      catch(...){failed("unknown worker startup error");}
    }
  }
  std::vector<int> ranked;
  for(int device=0;device<visible;++device)
    if(profiles[device].ready && profiles[device].usable)ranked.push_back(device);
  std::sort(ranked.begin(),ranked.end(),[&](int a,int b) {
    return profiles[a].single_time_for(units)<profiles[b].single_time_for(units);
  });
  if(ranked.empty())throw std::runtime_error("no usable GPU after dynamic calibration");
  const int limit=device_limit==0?visible:std::min(device_limit,visible);
  std::vector<int> active{ranked.front()};
  double span=profiles[active.front()].single_time_for(units);
  const double single_span=span;
  for(int device:ranked) {
    if(device==active.front() || static_cast<int>(active.size())>=limit)continue;
    auto trial=active;trial.push_back(device);
    const double predicted=dynamic_makespan(trial,profiles,units);
    // Admission must beat the best available single device, and a minimum
    // task must comfortably finish before the estimated end of the job.
    if(predicted<span*0.92 && profiles[device].time_for(1)<span*0.75) {
      active=std::move(trial);span=predicted;
    }
  }
  const auto length=static_cast<std::size_t>(orders)*projections;
  const auto bytes=length*sizeof(double),budget=std::size_t(256)*1024*1024;
  int chunks=1;
  if(bytes>=budget/4)active.resize(1);
  else {
    const auto record_bytes=bytes+static_cast<std::size_t>(projections)*(2*sizeof(DynamicResult)+2*sizeof(std::size_t)+1);
    chunks=static_cast<int>(std::min<std::size_t>(probes,(budget-3*bytes)/std::max<std::size_t>(1,record_bytes)));
    if(chunks<1){chunks=1;active.resize(1);}
  }
  // Learn the optimized single-device reference using useful production
  // work once per profile. Comparing only CSR scratch speeds could admit a
  // mixed queue that loses to the existing BSR/graph single-GPU path.
  const bool learning_single=!profiles[active.front()].single_observed;
  if(learning_single)active.resize(1);
  std::ostringstream policy;policy<<std::fixed<<std::setprecision(6)
      <<"KPM multi-GPU dynamic policy: visible="<<visible<<" eligible="<<ranked.size()<<" active="<<active.size()
      <<" preferred_device="<<active.front()<<" learning_single_reference="<<learning_single
      <<" estimated_single_s="<<single_span
      <<" estimated_active_s="<<(active.size()==1?single_span:span)
      <<"; automatic admission, full H per GPU, per-K queue";
  scalar_note(policy.str());
  for(int device:ranked)
    if(std::find(active.begin(),active.end(),device)==active.end())
      scalar_note("KPM multi-GPU device deferred: device="+std::to_string(device)+
          (learning_single?" reason=single_reference_learning":" reason=no_predicted_gain_or_task_memory_guard"));

  const auto single=[&](int device,const char* label) {
    const auto start=kpm_wall_seconds();DeviceWorkTimes measured;
    try {pool.get(device).submit([&,device] {
      try {
        compute_moments(n,nnz,rows,columns,values,diagonal,mr,mc,me,orders,probes,projections,seeds,moments,
            groups,group,phase,orbitals,trace,period,color,block,reuse,0,epoch);
        measured=get_workspace().last_times;
      } catch(...) {profiles[device].usable=false;release_workspace();throw;}
      return 0;
    }).get();}catch(...) {profiles[device].usable=false;throw;}
    const double wall=kpm_wall_seconds()-start;
    profiles[device].observe(units,wall,measured,true);
    std::ostringstream log;log<<std::fixed<<std::setprecision(6)<<"KPM multi-GPU "<<label<<": device="<<device
        <<" RHS="<<units<<" task_wall_s="<<wall<<" recurrence_s="<<measured.recurrence
        <<" reduction_s="<<measured.reduction<<" H2D_s="<<measured.upload<<" D2H_s="<<measured.download
        <<" selection_wall_s="<<measured.tuning<<" call_wall_s="<<kpm_wall_seconds()-began;
    scalar_note(log.str());kpm_profile_max(kpm::MaxGpuDevices,1);
  };

  try {
    if(active.size()==1) {
      single(active.front(),learning_single?"single-device reference":"preferred single-device");return 0;
    }
    DynamicQueue queue(projections,probes,chunks,active.size());
    std::vector<DynamicResult> results;
    std::vector<DynamicStats> stats(active.size());
    std::vector<std::future<int>> jobs;jobs.reserve(active.size());
    struct Drain {std::vector<std::future<int>>& jobs;~Drain(){for(auto& f:jobs)if(f.valid())f.wait();}} drain{jobs};(void)drain; // Lifetime guard: wait even during exception unwinding.
    for(int worker=0;worker<static_cast<int>(active.size());++worker)
      jobs.push_back(pool.get(active[worker]).submit([&,worker] {
        const int device=active[worker];
        bool first=true;
        try {
          DynamicTile task;
          while(queue.take(worker,active,profiles,units,task)) {
            const auto start=kpm_wall_seconds();
            DynamicResult result;result.tile=task;
            result.moments.resize(static_cast<std::size_t>(orders)*task.projections);
            const auto* local_phase=groups>0?static_cast<const cuDoubleComplex*>(phase)+
                static_cast<std::size_t>(task.p)*(n/orbitals):phase;
            compute_moments(n,nnz,rows,columns,values,diagonal,mr,mc,me,orders,task.probes,task.projections,
                seeds+task.p,result.moments.data(),groups,groups<0?group+task.p:group,local_phase,
                orbitals,trace,period,color,block,first?reuse:true,task.probe,epoch,&profiles[device]);
            first=false;
            const auto measured=get_workspace().last_times;
            const double wall=kpm_wall_seconds()-start;
            const int work=task.projections*task.probes;
            std::lock_guard<std::mutex> lock(queue.mutex);(void)lock;
            auto& profile=profiles[device];
            profile.observe(work,wall,measured);
            queue.busy_until[worker]=0;
            auto& report=stats[worker];if(!report.tasks)report.first=start;
            ++report.tasks;report.units+=work;report.wall+=wall;report.last=kpm_wall_seconds();
            report.times.kernels+=measured.kernels;report.times.recurrence+=measured.recurrence;
            report.times.reduction+=measured.reduction;report.times.upload+=measured.upload;
            report.times.download+=measured.download;report.times.tuning+=measured.tuning;
            results.push_back(std::move(result));
          }
        } catch(...) {
          {std::lock_guard<std::mutex> lock(queue.mutex);(void)lock;
            queue.cancelled=true;profiles[device].usable=false;}
          release_workspace();throw;
        }
        return 0;
      }));
    for(auto& f:jobs)f.get();
    if(queue.remaining!=0)throw std::logic_error("dynamic GPU queue incomplete");
    const double merge_began=kpm_wall_seconds();
    std::vector<std::vector<std::size_t>> owners(projections);
    for(std::size_t i=0;i<results.size();++i)
      for(int p=results[i].tile.p;p<results[i].tile.p+results[i].tile.projections;++p)owners[p].push_back(i);
    std::vector<long double> sums(orders);
    for(int p=0;p<projections;++p) {
      auto& list=owners[p];
      std::sort(list.begin(),list.end(),[&](std::size_t a,std::size_t b){return results[a].tile.probe<results[b].tile.probe;});
      std::fill(sums.begin(),sums.end(),0);int covered=0;
      for(auto i:list) {
        const auto& item=results[i];const auto& task=item.tile;
        if(task.probe!=covered)throw std::logic_error("dynamic GPU probe overlap/gap");
        covered+=task.probes;
        const auto offset=static_cast<std::size_t>(p-task.p)*orders;
        for(int m=0;m<orders;++m)sums[m]+=static_cast<long double>(item.moments[offset+m])*task.probes;
      }
      if(covered!=probes)throw std::logic_error("dynamic GPU probe coverage mismatch");
      for(int m=0;m<orders;++m)moments[static_cast<std::size_t>(p)*orders+m]=static_cast<double>(sums[m]/probes);
      moments[static_cast<std::size_t>(p)*orders]=trace;
    }
    const auto finished=kpm_wall_seconds();
    int used=0;
    for(int worker=0;worker<static_cast<int>(active.size());++worker) {
      const auto& report=stats[worker];if(report.tasks)++used;
      std::ostringstream log;log<<std::fixed<<std::setprecision(6)
          <<"KPM multi-GPU dynamic worker: device="<<active[worker]<<" tasks="<<report.tasks<<" RHS="<<report.units
          <<" start_offset_s="<<(report.tasks?report.first-began:0)
          <<" task_wall_s="<<report.wall<<" recurrence_s="<<report.times.recurrence
          <<" reduction_s="<<report.times.reduction<<" H2D_s="<<report.times.upload
          <<" D2H_s="<<report.times.download<<" selection_wall_s="<<report.times.tuning
          <<" final_wait_s="<<(report.tasks?finished-report.last:finished-began);
      scalar_note(log.str());
    }
    std::ostringstream log;log<<"KPM multi-GPU dynamic queue: tasks="<<results.size()<<" probe_quantum="<<queue.quantum
        <<" used_devices="<<used<<" wall_s="<<finished-began<<" merge_s="<<finished-merge_began;
    scalar_note(log.str());
    if(used>1)kpm_profile_count(kpm::MultiGpuCalls,1);
    kpm_profile_max(kpm::MaxGpuDevices,std::max(1,used));return 0;
  } catch(...) {
    // All loop futures have drained before this handler. Discard partial task
    // results and retry the original full probe set on a healthy device.
    kpm_profile_multi_fallback("dynamic worker failed; retry full job on healthy GPU");
    for(int device:ranked)if(profiles[device].usable) {
      try {single(device,"full-job retry");return 0;}catch(...) {}
    }
    throw std::runtime_error("all dynamic GPU workers failed");
  }
}
}

extern "C" int kpm_cuda_moments(int n, int nnz, const int* rows, const int* columns,
    const void* values, const double* diagonal, const int* mirror_rows, const int* mirror_columns,
    const int* mirror_entries, int num_moments, int num_probes, int projections, const std::int64_t* seeds,
    double* moments, char* error, int error_size,
    int groups, const int* group, const void* phase, int orbitals_per_atom, double trace_weight,
    int color_period, const int* color, int block_size, int reuse_operator, int device_count)
{
  kpm::PhaseTimer whole(kpm::GpuWall);(void)whole;
  try
  {
    const auto epoch=operator_epoch;
    int visible=1;
    check_cuda(cudaGetDeviceCount(&visible),"inspect visible GPUs");
    // gpu_devices=1 also isolates MPI ranks to their assigned current device.
    if(visible>1 && device_count!=1 && n>=16384 && num_moments>=512 && !multi_gpu_disabled)
    {
      try {
        return dynamic_gpu_moments(n,nnz,rows,columns,values,diagonal,mirror_rows,mirror_columns,
            mirror_entries,num_moments,num_probes,projections,seeds,moments,groups,group,phase,
            orbitals_per_atom,trace_weight,color_period,color,block_size,reuse_operator!=0,epoch,visible,device_count);
      }
      catch(const CudaError& e){kpm_profile_multi_fallback(cudaGetErrorString(e.status));}
      catch(const std::exception& e){kpm_profile_multi_fallback(e.what());}
      catch(...){kpm_profile_multi_fallback("dynamic GPU scheduling failed");}
      // Worker futures have drained; no partial moment result is reused.
      secondary_workers.reset();multi_gpu_disabled=true;reuse_operator=0;
      if(workspace)workspace->pattern_n=0;
    }
    compute_moments(n, nnz, rows, columns, values, diagonal, mirror_rows, mirror_columns,
        mirror_entries, num_moments, num_probes, projections, seeds, moments, groups, group, phase,
        orbitals_per_atom, trace_weight, color_period, color, block_size, reuse_operator != 0,0,epoch);
    kpm_profile_max(kpm::MaxGpuDevices,1);
    return 0;
  }
  catch (const CudaError& failure)
  {
    std::snprintf(error, error_size, "KPM CUDA: %s: %s", failure.operation,
        cudaGetErrorString(failure.status));
  }
  catch (const std::exception& failure)
  {
    std::snprintf(error, error_size, "KPM CUDA: %s", failure.what());
  }
  if(workspace)workspace->pattern_n=0;
  kpm_cuda_invalidate_operator();
  return 4;
}


namespace {
struct KSnapshot {
  int n=0;
  std::vector<int> rows,columns,mr,mc,me;
  std::vector<cuDoubleComplex> values;
  std::vector<double> diagonal;
  double center=0,width=0,safe_center=0,safe_width=0;
  std::uint64_t epoch=0;
};
std::atomic<std::uint64_t> snapshot_epoch{1};
thread_local std::unique_ptr<KSnapshot> captured_operator;
thread_local std::unique_ptr<DynamicGpuProfile> k_profile;
}
extern "C" int kpm_compute_moments(int,int,int*,int*,void*,int,int,int,
    const std::int64_t*,std::int64_t,double*,double*,double*,int,int,char*,int,
    int,const int*,const void*,int,double,int,int,const int*,int,int,int,double,double);

extern "C" int kpm_cuda_capture_operator(int n,int nnz,const int* rows,const int* columns,
    const void* values,const double* diagonal,const int* mr,const int* mc,const int* me,
    double center,double width,double safe_center,double safe_width)
{
  try {
    std::unique_ptr<KSnapshot> out(new KSnapshot);
    out->n=n;out->center=center;out->width=width;out->safe_center=safe_center;out->safe_width=safe_width;
    out->rows.assign(rows,rows+n+1);out->columns.assign(columns,columns+nnz);
    out->values.resize(nnz);
    if(nnz)std::memcpy(out->values.data(),values,static_cast<std::size_t>(nnz)*sizeof(cuDoubleComplex));
    out->diagonal.assign(diagonal,diagonal+n);
    if(mr){out->mr.assign(mr,mr+n+1);out->mc.assign(mc,mc+nnz);out->me.assign(me,me+nnz);}
    out->epoch=snapshot_epoch.fetch_add(1,std::memory_order_relaxed);
    captured_operator=std::move(out);return 0;
  }catch(...){captured_operator.reset();return 2;}
}
extern "C" int kpm_cuda_k_device_count() {
  int count=0;return cudaGetDeviceCount(&count)==cudaSuccess?count:0;
}
extern "C" int kpm_cuda_k_prepare(int n,int nnz,int* rows,int* columns,void* values,
    std::int64_t seed,int lanczos,void** snapshot,char* error,int size)
{
  *snapshot=nullptr;captured_operator.reset();
  int dummy=0;cuDoubleComplex unused{};double ignored[2]{},center=0,width=0;
  // CPU bounds keep the serial producer off GPUs that are computing older K.
  // Mode 4 exports after rescaling/indexing, with no moment recurrence.
  const int status=kpm_compute_moments(n,nnz,rows,columns,values,2,1,1,&seed,seed,
      &center,&width,ignored,0,0,error,size,0,&dummy,&unused,n,n,lanczos,1,&dummy,1,4,1,0,0);
  if(status || !captured_operator){captured_operator.reset();return status?status:2;}
  *snapshot=captured_operator.release();return 0;
}
extern "C" void kpm_cuda_k_destroy(void* snapshot){delete static_cast<KSnapshot*>(snapshot);}
extern "C" int kpm_cuda_k_calibrate(void* snapshot,int orders,double* costs,char* error,int size)
{
  const auto& h=*static_cast<KSnapshot*>(snapshot);
  try {
    k_profile.reset(new DynamicGpuProfile);
    check_cuda(cudaGetDevice(&k_profile->device),"inspect K queue device");
    calibrate_dynamic_gpu(*k_profile,h.n,h.columns.size(),h.rows.data(),h.columns.data(),h.values.data(),
        h.diagonal.data(),h.mr.empty()?nullptr:h.mr.data(),h.mc.data(),h.me.data(),orders,1,true);
    if(!k_profile->usable)throw std::runtime_error(k_profile->reason.empty()?"no valid CSR calibration":k_profile->reason);
    for(int i=1;i<=80;++i)costs[i]=k_profile->time_for(i);
    costs[0]=0;return 0;
  }catch(const CudaError& e){
    std::snprintf(error,size,"K queue calibration: %s: %s",e.operation,cudaGetErrorString(e.status));
  }catch(const std::exception& e){std::snprintf(error,size,"K queue calibration: %s",e.what());}
  k_profile.reset();return 4;
}
extern "C" int kpm_cuda_k_compute(void* snapshot,int orders,int probes,int projections,
    const std::int64_t* seeds,double* moments,int groups,const int* group,const void* phase,
    int orbitals,double trace,int period,const int* color,int block,int reuse,int bounded,
    double* center,double* width,double* timing,char* error,int size)
{
  const auto& h=*static_cast<KSnapshot*>(snapshot);
  *center=h.center;*width=h.width;
  const int empty_column=1;const cuDoubleComplex empty_value{};
  const int* columns=h.columns.empty()?&empty_column:h.columns.data();
  const void* values=h.values.empty()?static_cast<const void*>(&empty_value):h.values.data();
  try {
    compute_moments(h.n,h.columns.size(),h.rows.data(),columns,values,h.diagonal.data(),
        h.mr.empty()?nullptr:h.mr.data(),h.mc.data(),h.me.data(),orders,probes,projections,seeds,moments,
        groups,group,phase,orbitals,trace,period,color,block,reuse!=0,0,h.epoch,bounded?k_profile.get():nullptr);
    const auto& t=get_workspace().last_times;
    timing[0]=t.recurrence;timing[1]=t.reduction;timing[2]=t.tuning;timing[3]=t.upload;timing[4]=t.download;
    for(std::size_t i=0;i<static_cast<std::size_t>(orders)*projections;++i)
      if(!std::isfinite(moments[i]) || std::abs(moments[i])>1.001*trace)return 3;
    return 0;
  }catch(const CudaError& e){
    std::snprintf(error,size,"K queue GPU: %s: %s",e.operation,cudaGetErrorString(e.status));
  }catch(const std::exception& e){std::snprintf(error,size,"K queue GPU: %s",e.what());}
  release_workspace();return 4;
}
extern "C" int kpm_cuda_k_safe_scale(void* snapshot) {
  auto& h=*static_cast<KSnapshot*>(snapshot);
  if(h.center==h.safe_center && h.width==h.safe_width)return 0;
  const double ratio=h.width/h.safe_width,shift=(h.center-h.safe_center)/h.safe_width;
  for(auto& d:h.diagonal)d=d*ratio+shift;
  for(auto& value:h.values){value.x*=ratio;value.y*=ratio;}
  h.center=h.safe_center;h.width=h.safe_width;
  h.epoch=snapshot_epoch.fetch_add(1,std::memory_order_relaxed);
  return 1;
}

namespace {
struct BoundsBlasError { cublasStatus_t status; };
void bounds_blas_check(cublasStatus_t status) {
  if(status!=CUBLAS_STATUS_SUCCESS)throw BoundsBlasError{status};
}
__global__ void bounds_product(SparseMatrix matrix,int n,const cuDoubleComplex* current,
    const cuDoubleComplex* previous,cuDoubleComplex* result,double beta) {
  for(std::size_t row=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
      row<static_cast<std::size_t>(n);row+=static_cast<std::size_t>(gridDim.x)*blockDim.x) {
    auto value=sparse_product<1>(matrix,row,current,0);
    value.x-=beta*previous[row].x;value.y-=beta*previous[row].y;result[row]=value;
  }
}
}
extern "C" int kpm_cuda_device_identity(char* identity,int size) {
  int device=0;if(cudaGetDevice(&device)!=cudaSuccess)return 4;
#if CUDART_VERSION >= 10000
  cudaDeviceProp property{};
  if(cudaGetDeviceProperties(&property,device)!=cudaSuccess)return 4;
  const auto& uuid=property.uuid;
  if(size<33)return 4;
  for(int b=0;b<16;++b)std::snprintf(identity+2*b,size-2*b,"%02x",static_cast<unsigned char>(uuid.bytes[b]));
  return 0;
#else
  return cudaDeviceGetPCIBusId(identity,size,device)==cudaSuccess?0:4;
#endif
}
extern "C" int kpm_cuda_set_worker_device(int ordinal) {
  return cudaSetDevice(ordinal)==cudaSuccess?0:4;
}
// Only three recurrence vectors; no n*steps history or eigenstate solve.
extern "C" int kpm_cuda_lanczos_bounds(int n,int nnz,const int* rows,const int* columns,
    const void* values,const double* diagonal,const int* mr,const int* mc,const int* me,
    const void* initial,int steps,double* alpha,double* beta,int* used,char* error,int error_size) {
  *used=0;
  try {
    kpm::PhaseTimer whole(kpm::GpuBounds);(void)whole;
    auto& w=get_workspace();const auto q=w.stream.get();
    w.operator_ready=false;w.operator_sorted=false;w.pattern_n=0;
    const auto mirrored=mr?static_cast<std::size_t>(nnz):0;
    w.rows.reserve(static_cast<std::size_t>(n)+1);w.columns.reserve(nnz);w.values.reserve(nnz);
    w.diagonal.reserve(n);w.mirror_rows.reserve(mr?static_cast<std::size_t>(n)+1:0);
    w.mirror_columns.reserve(mirrored);w.mirror_entries.reserve(mirrored);
    w.current.reserve(n);w.previous.reserve(n);
    DeviceArray<cuDoubleComplex> residual(n);
    if(!w.bounds_blas) {
      cublasHandle_t handle=nullptr;
      bounds_blas_check(cublasCreate(&handle));
      const auto status=cublasSetStream(handle,q);
      if(status!=CUBLAS_STATUS_SUCCESS){cublasDestroy(handle);bounds_blas_check(status);}
      w.bounds_blas=handle;
    }
    SparseMatrix matrix{w.rows.get(),w.columns.get(),w.values.get(),w.diagonal.get(),
      mr?w.mirror_rows.get():nullptr,mr?w.mirror_columns.get():nullptr,
      mr?w.mirror_entries.get():nullptr,1,nnz,w.properties.sharedMemPerBlock};
    kpm::CudaTimeline timing(q,w.events);
    timing.begin(kpm::GpuUpload);
    w.rows.upload(rows,static_cast<std::size_t>(n)+1,q);w.columns.upload(columns,nnz,q);w.values.upload(values,nnz,q);
    w.diagonal.upload(diagonal,n,q);w.mirror_rows.upload(mr,mr?static_cast<std::size_t>(n)+1:0,q);
    w.mirror_columns.upload(mc,mirrored,q);w.mirror_entries.upload(me,mirrored,q);
    w.current.upload(initial,n,q);timing.end();
    auto* current=w.current.get();auto* previous=w.previous.get();auto* next=residual.get();
    timing.begin(kpm::GpuKernels);
    check_cuda(cudaMemsetAsync(previous,0,static_cast<std::size_t>(n)*sizeof(*previous),q),"clear Lanczos vector");
    double old_beta=0;
    for(int step=0;step<steps;++step) {
      const auto blocks=std::min<std::size_t>(max_blocks,1+(static_cast<std::size_t>(n)-1)/threads);
      bounds_product<<<blocks,threads,0,q>>>(matrix,n,current,previous,next,old_beta);
      check_cuda(cudaGetLastError(),"launch Lanczos bounds product");
      cuDoubleComplex a;bounds_blas_check(cublasZdotc(w.bounds_blas,n,current,1,next,1,&a));
      if(!std::isfinite(a.x))throw std::domain_error("non-finite Lanczos bounds diagonal");
      alpha[step]=a.x;const auto minus=make_cuDoubleComplex(-a.x,0);
      bounds_blas_check(cublasZaxpy(w.bounds_blas,n,&minus,current,1,next,1));
      double b=0;bounds_blas_check(cublasDznrm2(w.bounds_blas,n,next,1,&b));
      if(!std::isfinite(b))throw std::domain_error("non-finite Lanczos bounds residual");
      beta[step]=b;*used=step+1;
      if(step+1==steps || b<=64*std::numeric_limits<double>::epsilon())break;
      const double scale=1/b;bounds_blas_check(cublasZdscal(w.bounds_blas,n,&scale,next,1));
      auto* spare=previous;previous=current;current=next;next=spare;old_beta=b;
    }
    timing.end();timing.collect();
    w.operator_n=n;w.operator_nnz=nnz;w.operator_block_size=1;w.operator_blocks=false;
    w.operator_rows=static_cast<std::size_t>(n)+1;w.operator_columns=nnz;w.operator_values=nnz;w.operator_epoch=operator_epoch;w.operator_ready=true;
    kpm_profile_count(kpm::GpuBoundsCalls,1);
    return 0;
  }catch(const CudaError& e) {
    kpm_cuda_invalidate_operator();
    std::snprintf(error,error_size,"KPM CUDA bounds: %s: %s",e.operation,cudaGetErrorString(e.status));
    if(e.status==cudaErrorMemoryAllocation) {cudaGetLastError();return 2;}return 4;
  }catch(const BoundsBlasError& e) {
    kpm_cuda_invalidate_operator();std::snprintf(error,error_size,"KPM CUDA bounds: cuBLAS error %d",int(e.status));
    return e.status==CUBLAS_STATUS_ALLOC_FAILED?2:4;
  }catch(const std::domain_error&) {
    kpm_cuda_invalidate_operator();return 3;
  }catch(const std::exception& e) {
    kpm_cuda_invalidate_operator();std::snprintf(error,error_size,"KPM CUDA bounds: %s",e.what());return 2;
  }
}
