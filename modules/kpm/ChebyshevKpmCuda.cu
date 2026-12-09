/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#include <cuda_runtime.h>
#include <cuComplex.h>

#include <algorithm>
#include <cstddef>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <utility>
#include <vector>

namespace
{
  constexpr int threads = 256;
  constexpr int warp_size = 32;
  constexpr int max_blocks = 512;
  constexpr int max_probe_lanes = 8;
  constexpr int rows_per_seed = 128;
  constexpr int steps_per_reduction = 16;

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
      explicit DeviceArray(std::size_t count)
      {
        if (count != 0)
          check_cuda(cudaMalloc(reinterpret_cast<void**>(&_data), count * sizeof(T)),
              "allocate device memory");
      }

      ~DeviceArray()
      {
        if (_data)
          cudaFree(_data);
      }

      DeviceArray(const DeviceArray&) = delete;
      DeviceArray& operator=(const DeviceArray&) = delete;

      T* get() const { return _data; }

      void upload(const void* data, std::size_t count, cudaStream_t stream) const
      {
        if (count != 0)
          check_cuda(cudaMemcpyAsync(_data, data, count * sizeof(T), cudaMemcpyHostToDevice, stream),
              "copy data to device");
      }

    private:
      T* _data = nullptr;
  };

  struct SparseMatrix
  {
    const int* rows;
    const int* columns;
    const cuDoubleComplex* values;
    const double* diagonal;
    const int* mirror_rows;
    const int* mirror_columns;
    const int* mirror_entries;
    int block_size;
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
      const int* mirror_columns, const int* mirror_entries)
  {
    if (block_size <= 1 || n % block_size != 0)
      return {};

    const int block_rows = n / block_size;
    const auto block_area = static_cast<std::size_t>(block_size) * block_size;
    const auto entries = (mirror_rows ? 2u : 1u) * static_cast<std::size_t>(nnz) + n;
    // At least the diagonal blocks are needed. Skip formats with over 50% padding.
    if (block_area > 2 * entries / block_rows)
      return {};

    BlockCsr bsr;
    bsr.rows.push_back(0);
    std::vector<int> block_slot(block_rows, -1);

    const auto max_packed_blocks = std::min(2 * entries / block_area,
        static_cast<std::size_t>(std::numeric_limits<int>::max()));

    for (int block = 0; block < block_rows; ++block)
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
      if (excess_padding)
        return {};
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
      for (std::size_t row = first_row; row < static_cast<std::size_t>(n); row += stride)
      {
        const auto index = row * Lanes + lane;
        const auto input = current[index];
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

  template <int Lanes>
  void compute_batch(const SparseMatrix& matrix, int n, int probes, int num_moments,
      int first_probe, int projections, cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial,
      double* products, cudaStream_t stream)
  {
    const auto rows_per_block = threads / Lanes;
    const int blocks = std::min(max_blocks, 1 + (n - 1) / rows_per_block);
    const int num_steps = num_moments / 2;
    const int partial_lanes = projections > 1 ? Lanes : 1;
    for (int step = 1; step <= num_steps; ++step)
    {
      const int slot = (step - 1) % steps_per_reduction;
      advance_probes<Lanes><<<blocks, threads, 0, stream>>>(matrix, n, probes, step == 1,
          projections > 1, current, previous, partial + slot * blocks * partial_lanes);
      check_cuda(cudaGetLastError(), "launch Chebyshev recurrence");
      std::swap(current, previous);

      if (slot + 1 == steps_per_reduction || step == num_steps)
      {
        const dim3 grid(slot + 1, std::min(probes, projections));
        reduce_products<<<grid, threads, 0, stream>>>(
            partial, blocks, step - slot, num_moments, first_probe, projections, probes, partial_lanes, products);
        check_cuda(cudaGetLastError(), "launch moment reduction");
      }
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
    if (probes > 4)
      return 8;
    if (probes > 2)
      return 4;
    return probes;
  }

  void compute_moments(int n, int nnz, const int* rows, const int* columns, const void* values,
      const double* diagonal, const int* mirror_rows, const int* mirror_columns,
      const int* mirror_entries, int num_moments, int num_probes, int projections, const std::int64_t* initial_seeds,
      double* moments, int groups, const int* group, const void* phase, int orbitals_per_atom,
      double trace_weight, int color_period, const int* color, int block_size)
  {
    const Stream stream;
    const auto queue = stream.get();
    auto bsr = pack_blocks(n, block_size, nnz, rows, columns, values, diagonal,
        mirror_rows, mirror_columns, mirror_entries);
    const bool use_blocks = !bsr.rows.empty();
    const auto row_count = use_blocks ? bsr.rows.size() : static_cast<std::size_t>(n) + 1;
    const auto column_count = use_blocks ? bsr.columns.size() : static_cast<std::size_t>(nnz);
    const auto value_count = use_blocks ? bsr.values.size() : static_cast<std::size_t>(nnz);
    const std::size_t diagonal_count = use_blocks ? 0 : n;
    const std::size_t mirror_size = !use_blocks && mirror_rows ? nnz : 0;
    const std::size_t mirror_row_count = mirror_size > 0 ? row_count : 0;
    const DeviceArray<int> d_rows(row_count), d_columns(column_count);
    const DeviceArray<cuDoubleComplex> d_values(value_count);
    const DeviceArray<double> d_diagonal(diagonal_count);
    const DeviceArray<int> d_mirror_rows(mirror_row_count);
    const DeviceArray<int> d_mirror_columns(mirror_size), d_mirror_entries(mirror_size);
    d_rows.upload(use_blocks ? bsr.rows.data() : rows, row_count, queue);
    d_columns.upload(use_blocks ? bsr.columns.data() : columns, column_count, queue);
    d_values.upload(use_blocks ? static_cast<const void*>(bsr.values.data()) : values, value_count, queue);
    d_diagonal.upload(diagonal, diagonal_count, queue);
    d_mirror_rows.upload(mirror_rows, mirror_row_count, queue);
    d_mirror_columns.upload(mirror_columns, mirror_size, queue);
    d_mirror_entries.upload(mirror_entries, mirror_size, queue);
    const SparseMatrix matrix{d_rows.get(), d_columns.get(), d_values.get(), d_diagonal.get(),
      d_mirror_rows.get(), d_mirror_columns.get(), d_mirror_entries.get(), use_blocks ? block_size : 1};

    if (use_blocks)
    {
      check_cuda(cudaStreamSynchronize(queue), "finish sparse matrix upload");
      bsr = {};
    }

    const std::size_t projected_rows = groups < 0 ? projections : (groups > 0 ? n : 0);
    const DeviceArray<int> d_group(projected_rows);
    const int atoms = n / orbitals_per_atom;
    const auto phase_count = groups > 0 ? static_cast<std::size_t>(atoms) * projections : 0;
    const DeviceArray<cuDoubleComplex> d_phase(phase_count);
    d_group.upload(group, projected_rows, queue);
    d_phase.upload(phase, phase_count, queue);
    const std::size_t colored_rows = color_period > 1 ? n : 0;
    const DeviceArray<int> d_color(colored_rows);
    d_color.upload(color, colored_rows, queue);
    const int random_size = groups > 0 ? groups : n;
    const int chunks = 1 + (random_size - 1) / rows_per_seed;
    const int total_probes = num_probes * projections;
    const auto moment_count = static_cast<std::size_t>(num_moments) * projections;
    const DeviceArray<double> products(moment_count);
    std::size_t free_device_bytes, total_device_bytes;
    check_cuda(cudaMemGetInfo(&free_device_bytes, &total_device_bytes), "query device memory");
    const auto lane_bytes = 2 * static_cast<std::size_t>(n) * sizeof(cuDoubleComplex) +
        static_cast<std::size_t>(chunks) * sizeof(std::uint64_t) +
        steps_per_reduction * max_blocks * sizeof(double2);
    int batch_limit = max_probe_lanes;
    while (batch_limit > 1 &&
        static_cast<std::size_t>(probe_lanes(std::min(total_probes, batch_limit))) > free_device_bytes / lane_bytes)
      batch_limit /= 2;
    const auto max_lanes = static_cast<std::size_t>(probe_lanes(std::min(total_probes, batch_limit)));
    std::vector<std::uint64_t> seeds(chunks * max_lanes);
    const DeviceArray<std::uint64_t> d_seeds(seeds.size());
    const DeviceArray<cuDoubleComplex> current(n * max_lanes), previous(n * max_lanes);
    const DeviceArray<double2> partial(steps_per_reduction * max_blocks * (projections > 1 ? max_lanes : 1));
    const std::size_t moment_bytes = moment_count * sizeof(double);
    check_cuda(cudaMemsetAsync(products.get(), 0, moment_bytes, queue), "clear moment sums");

    std::vector<std::uint64_t> states(initial_seeds, initial_seeds + projections);
    auto cycle_seeds = states;
    for (int first_probe = 0; first_probe < total_probes; )
    {
      const int probes = std::min(batch_limit, total_probes - first_probe);
      const int lanes = probe_lanes(probes);
      if (groups < 0)
      {
        const auto count = static_cast<std::size_t>(n) * lanes;
        const auto blocks = 1 + (count - 1) / threads;
        basis_probes<<<blocks, threads, 0, queue>>>(count, lanes, probes, projections,
            first_probe, d_group.get(), std::sqrt(trace_weight), current.get());
        check_cuda(cudaGetLastError(), "launch exact local basis initialization");
      }
      else
      {
      // Save chunk starts in CPU probe order so seeds match across backends and k-points.
      for (int lane = 0; lane < probes; ++lane)
      {
        const int probe = first_probe + lane;
        const int projection = probe % projections;
        const bool new_cycle = (probe / projections) % color_period == 0;
        if (new_cycle)
          cycle_seeds[projection] = states[projection];
        auto lane_state = cycle_seeds[projection];
        for (int chunk = 0; chunk < chunks; ++chunk)
        {
          seeds[static_cast<std::size_t>(chunk) * lanes + lane] = lane_state;
          const int rows_in_chunk = std::min(rows_per_seed, random_size - chunk * rows_per_seed);
          for (int row = 0; row < rows_in_chunk; ++row)
            lane_state = next_random_state(lane_state);
        }
        if (new_cycle)
          states[projection] = lane_state;
      }

      const auto seed_count = static_cast<std::size_t>(chunks) * lanes;
      d_seeds.upload(seeds.data(), seed_count, queue);
      const int init_blocks = 1 + (seed_count - 1) / threads;
      fill_probes<<<init_blocks, threads, 0, queue>>>(random_size, lanes, probes, seed_count,
          d_seeds.get(), groups > 0 ? previous.get() : current.get(), d_color.get(), color_period, first_probe);
      check_cuda(cudaGetLastError(), "launch random probe initialization");
      if (groups > 0)
      {
        const auto count = projected_rows * lanes;
        const int blocks = 1 + (count - 1) / threads;
        project_probes<<<blocks, threads, 0, queue>>>(count, lanes, probes,
            d_group.get(), d_phase.get(), atoms, orbitals_per_atom, projections, first_probe,
            previous.get(), current.get());
        check_cuda(cudaGetLastError(), "launch Bloch projection");
      }

      } // basis or stochastic initialization

      switch (lanes)
      {
        case 1:
          compute_batch<1>(matrix, n, probes, num_moments, first_probe, projections, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 2:
          compute_batch<2>(matrix, n, probes, num_moments, first_probe, projections, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 4:
          compute_batch<4>(matrix, n, probes, num_moments, first_probe, projections, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 8:
          compute_batch<8>(matrix, n, probes, num_moments, first_probe, projections, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
      }

      first_probe += probes;
      if (first_probe < total_probes)
        check_cuda(cudaStreamSynchronize(queue), "finish probe batch");
    }

    check_cuda(cudaMemcpyAsync(moments, products.get(), moment_bytes, cudaMemcpyDeviceToHost, queue),
        "copy moment sums to host");
    check_cuda(cudaStreamSynchronize(queue), "finish moment expansion");
    for (int projection = 0; projection < projections; ++projection)
      normalize_products(moments + static_cast<std::size_t>(projection) * num_moments,
          num_moments, num_probes, trace_weight);
  }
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

extern "C" int kpm_cuda_moments(int n, int nnz, const int* rows, const int* columns,
    const void* values, const double* diagonal, const int* mirror_rows, const int* mirror_columns,
    const int* mirror_entries, int num_moments, int num_probes, int projections, const std::int64_t* seeds,
    double* moments, char* error, int error_size,
    int groups, const int* group, const void* phase, int orbitals_per_atom, double trace_weight,
    int color_period, const int* color, int block_size)
{
  try
  {
    compute_moments(n, nnz, rows, columns, values, diagonal, mirror_rows, mirror_columns,
        mirror_entries, num_moments, num_probes, projections, seeds, moments, groups, group, phase,
        orbitals_per_atom, trace_weight, color_period, color, block_size);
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
  return 4;
}
