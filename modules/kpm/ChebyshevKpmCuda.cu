/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#include <cuda_runtime.h>
#include <cuComplex.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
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

  struct Csr
  {
    const int* rows;
    const int* columns;
    const cuDoubleComplex* values;
    const double* diagonal;
    const int* mirror_rows;
    const int* mirror_columns;
    const int* mirror_entries;
  };

  __host__ __device__ std::uint64_t next_random_state(std::uint64_t state)
  {
    // The same xorshift64 stream as in ChebyshevKpm.f90.
    state ^= state << 13;
    state ^= state >> 7;
    return state ^ (state << 17);
  }

  __global__ void fill_probes(int n, int lanes, int probes, std::size_t seed_count,
      const std::uint64_t* seeds, cuDoubleComplex* vectors)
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
      const double real = (phase == 0) - (phase == 2);
      const double imag = (phase == 1) - (phase == 3);
      vectors[row * lanes + lane] = make_cuDoubleComplex(real, imag);
    }
  }

  __global__ void project_probes(std::size_t count, int lanes, int probes, const int* group,
      const cuDoubleComplex* phase, const cuDoubleComplex* reference, cuDoubleComplex* vectors)
  {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const int lane = index % lanes;
    if (index >= count || lane >= probes)
      return;

    const auto row = index / lanes;
    const int channel = group[row];
    vectors[index] = channel == 0 ? make_cuDoubleComplex(0.0, 0.0) :
        cuCmul(phase[row], reference[static_cast<std::size_t>(channel - 1) * lanes + lane]);
  }

  __device__ double2 warp_sum(double2 sum)
  {
    for (int offset = warp_size / 2; offset > 0; offset /= 2)
    {
      sum.x += __shfl_down_sync(0xffffffff, sum.x, offset);
      sum.y += __shfl_down_sync(0xffffffff, sum.y, offset);
    }
    return sum;
  }

  // Every thread in a block participates. The total is returned to thread zero.
  __device__ double2 block_sum(double2 sum)
  {
    constexpr int warps = threads / warp_size;
    __shared__ double2 warp_sums[warps];
    const int lane = threadIdx.x % warp_size;
    const int warp = threadIdx.x / warp_size;

    sum = warp_sum(sum);
    if (lane == 0)
      warp_sums[warp] = sum;
    __syncthreads();

    if (warp == 0)
    {
      sum = lane < warps ? warp_sums[lane] : make_double2(0.0, 0.0);
      sum = warp_sum(sum);
    }
    return sum;
  }

  template <int Lanes>
  __global__ void advance_probes(Csr matrix, int n, int probes, bool first_step,
      const cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial)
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
        auto sum = make_cuDoubleComplex(matrix.diagonal[row] * input.x, matrix.diagonal[row] * input.y);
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

    const auto sums = block_sum(products);
    if (threadIdx.x == 0)
      partial[blockIdx.x] = sums;
  }

  __global__ void reduce_products(const double2* partial, int blocks, int first_step,
      int num_moments, double* products)
  {
    const int slot = blockIdx.x;
    double2 sum = make_double2(0.0, 0.0);
    for (int i = threadIdx.x; i < blocks; i += blockDim.x)
    {
      const auto value = partial[slot * blocks + i];
      sum.x += value.x;
      sum.y += value.y;
    }

    sum = block_sum(sum);
    if (threadIdx.x == 0)
    {
      const int step = first_step + slot;
      products[2 * step - 1] += sum.x;
      if (step <= (num_moments - 1) / 2)
        products[2 * step] += sum.y;
    }
  }

  template <int Lanes>
  void compute_batch(const Csr& matrix, int n, int probes, int num_moments,
      cuDoubleComplex* current, cuDoubleComplex* previous, double2* partial,
      double* products, cudaStream_t stream)
  {
    const auto rows_per_block = threads / Lanes;
    const int blocks = std::min(max_blocks, 1 + (n - 1) / rows_per_block);
    const int num_steps = num_moments / 2;
    for (int step = 1; step <= num_steps; ++step)
    {
      const int slot = (step - 1) % steps_per_reduction;
      advance_probes<Lanes><<<blocks, threads, 0, stream>>>(matrix, n, probes, step == 1,
          current, previous, partial + slot * blocks);
      check_cuda(cudaGetLastError(), "launch Chebyshev recurrence");
      std::swap(current, previous);

      if (slot + 1 == steps_per_reduction || step == num_steps)
      {
        reduce_products<<<slot + 1, threads, 0, stream>>>(
            partial, blocks, step - slot, num_moments, products);
        check_cuda(cudaGetLastError(), "launch moment reduction");
      }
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
      const int* mirror_entries, int num_moments, int num_probes, std::int64_t* seed,
      double* moments, int groups, const int* group, const void* phase, double trace_weight)
  {
    const Stream stream;
    const auto queue = stream.get();
    const std::size_t row_count = static_cast<std::size_t>(n) + 1;
    const std::size_t mirror_size = mirror_rows ? nnz : 0;
    const std::size_t mirror_row_count = mirror_rows ? row_count : 0;
    const DeviceArray<int> d_rows(row_count), d_columns(nnz);
    const DeviceArray<cuDoubleComplex> d_values(nnz);
    const DeviceArray<double> d_diagonal(n);
    const DeviceArray<int> d_mirror_rows(mirror_row_count);
    const DeviceArray<int> d_mirror_columns(mirror_size), d_mirror_entries(mirror_size);
    d_rows.upload(rows, row_count, queue);
    d_columns.upload(columns, nnz, queue);
    d_values.upload(values, nnz, queue);
    d_diagonal.upload(diagonal, n, queue);
    d_mirror_rows.upload(mirror_rows, mirror_row_count, queue);
    d_mirror_columns.upload(mirror_columns, mirror_size, queue);
    d_mirror_entries.upload(mirror_entries, mirror_size, queue);
    const Csr matrix{d_rows.get(), d_columns.get(), d_values.get(), d_diagonal.get(),
      d_mirror_rows.get(), d_mirror_columns.get(), d_mirror_entries.get()};

    const auto max_lanes = static_cast<std::size_t>(probe_lanes(std::min(num_probes, max_probe_lanes)));
    const std::size_t projected_rows = groups > 0 ? n : 0;
    const DeviceArray<int> d_group(projected_rows);
    const DeviceArray<cuDoubleComplex> d_phase(projected_rows);
    d_group.upload(group, projected_rows, queue);
    d_phase.upload(phase, projected_rows, queue);
    const int random_size = groups > 0 ? groups : n;
    const int chunks = 1 + (random_size - 1) / rows_per_seed;
    std::vector<std::uint64_t> seeds(chunks * max_lanes);
    const DeviceArray<std::uint64_t> d_seeds(seeds.size());
    const DeviceArray<cuDoubleComplex> current(n * max_lanes), previous(n * max_lanes);
    const DeviceArray<double2> partial(steps_per_reduction * max_blocks);
    const DeviceArray<double> products(num_moments);
    const std::size_t moment_bytes = static_cast<std::size_t>(num_moments) * sizeof(double);
    check_cuda(cudaMemsetAsync(products.get(), 0, moment_bytes, queue), "clear moment sums");

    auto state = static_cast<std::uint64_t>(*seed);
    for (int first_probe = 0; first_probe < num_probes; )
    {
      const int probes = std::min(max_probe_lanes, num_probes - first_probe);
      const int lanes = probe_lanes(probes);
      // Save chunk starts in CPU probe order so seeds match across backends and k-points.
      for (int lane = 0; lane < probes; ++lane)
      {
        for (int chunk = 0; chunk < chunks; ++chunk)
        {
          seeds[static_cast<std::size_t>(chunk) * lanes + lane] = state;
          const int rows_in_chunk = std::min(rows_per_seed, random_size - chunk * rows_per_seed);
          for (int row = 0; row < rows_in_chunk; ++row)
            state = next_random_state(state);
        }
      }

      const auto seed_count = static_cast<std::size_t>(chunks) * lanes;
      d_seeds.upload(seeds.data(), seed_count, queue);
      const int init_blocks = 1 + (seed_count - 1) / threads;
      fill_probes<<<init_blocks, threads, 0, queue>>>(random_size, lanes, probes, seed_count,
          d_seeds.get(), groups > 0 ? previous.get() : current.get());
      check_cuda(cudaGetLastError(), "launch random probe initialization");
      if (groups > 0)
      {
        const auto count = projected_rows * lanes;
        const int blocks = 1 + (count - 1) / threads;
        project_probes<<<blocks, threads, 0, queue>>>(count, lanes, probes,
            d_group.get(), d_phase.get(), previous.get(), current.get());
        check_cuda(cudaGetLastError(), "launch Bloch projection");
      }

      switch (lanes)
      {
        case 1:
          compute_batch<1>(matrix, n, probes, num_moments, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 2:
          compute_batch<2>(matrix, n, probes, num_moments, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 4:
          compute_batch<4>(matrix, n, probes, num_moments, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
        case 8:
          compute_batch<8>(matrix, n, probes, num_moments, current.get(), previous.get(),
              partial.get(), products.get(), queue);
          break;
      }

      first_probe += probes;
      if (first_probe < num_probes)
        check_cuda(cudaStreamSynchronize(queue), "finish probe batch");
    }

    check_cuda(cudaMemcpyAsync(moments, products.get(), moment_bytes, cudaMemcpyDeviceToHost, queue),
        "copy moment sums to host");
    check_cuda(cudaStreamSynchronize(queue), "finish moment expansion");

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
    std::memcpy(seed, &state, sizeof(state));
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
  return 0;
}

extern "C" int kpm_cuda_moments(int n, int nnz, const int* rows, const int* columns,
    const void* values, const double* diagonal, const int* mirror_rows, const int* mirror_columns,
    const int* mirror_entries, int num_moments, int num_probes, std::int64_t* seed,
    double* moments, char* error, int error_size,
    int groups, const int* group, const void* phase, double trace_weight)
{
  try
  {
    compute_moments(n, nnz, rows, columns, values, diagonal, mirror_rows, mirror_columns,
        mirror_entries, num_moments, num_probes, seed, moments, groups, group, phase, trace_weight);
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
