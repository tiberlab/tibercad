/*
 * This file is part of tiberCAD.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file CudaRuntime.cpp
 * \brief Shared CUDA device selection without CUDA SDK types in the API.
 *
 * \note Implementation of the public CudaRuntime interface; not a public header.
 */

#include "tibercad/utils/CudaRuntime.h"

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <mutex>
#include <sstream>
#include <stdexcept>

#ifdef TC_HAVE_CUDA
#include <cuda_runtime_api.h>
#endif

namespace
{
  // Legacy external solvers use a process-global environment variable.
  std::recursive_mutex& selection_mutex()
  {
    static std::recursive_mutex mutex;
    return mutex;
  }

  int set_legacy_device(const char* value)
  {
#ifdef _WIN32
    return _putenv_s("CUDA_SELECT_GPU", value ? value : "");
#else
    return value ? ::setenv("CUDA_SELECT_GPU", value, 1) : ::unsetenv("CUDA_SELECT_GPU");
#endif
  }

#ifdef TC_HAVE_CUDA
  bool nonnegative_integer(const char* text, int& value)
  {
    if (!text || !*text) return false;
    errno = 0;
    char* end = nullptr;
    const long number = std::strtol(text, &end, 10);
    if (errno || *end || number < 0 || number > INT_MAX) return false;
    value = static_cast<int>(number);
    return true;
  }

  void check(cudaError_t status, const char* operation)
  {
    if (status != cudaSuccess)
      throw std::runtime_error(std::string("CUDA: ") + operation + ": " + cudaGetErrorString(status));
  }
#endif

  CudaRuntime::DeviceInfo select_visible_device()
  {
#ifndef TC_HAVE_CUDA
    throw std::runtime_error("CUDA was requested, but this TiberCAD core was built without CUDA support.");
#else
    // Device ordering is fixed by the launcher (or explicit pre-MPI client
    // preparation). Do not mutate process-wide environment during a solve.
    CudaRuntime::DeviceInfo info;
    check(cudaGetDeviceCount(&info.visible_devices), "enumerate visible GPUs");
    if (info.visible_devices < 1)
      throw std::runtime_error("CUDA: no visible GPU; check the job's GPU allocation and CUDA_VISIBLE_DEVICES.");

    int local_rank = 0;
    const char* rank_variables[] = {
      "OMPI_COMM_WORLD_LOCAL_RANK", "MPI_LOCALRANKID",
      "MV2_COMM_WORLD_LOCAL_RANK", "SLURM_LOCALID"
    };
    for (const auto* variable : rank_variables)
      if (nonnegative_integer(std::getenv(variable), local_rank)) break;
    info.ordinal = local_rank % info.visible_devices;

    const char* requested = std::getenv("CUDA_SELECT_GPU");
    const char* visible = std::getenv("CUDA_VISIBLE_DEVICES");
    // Older job scripts copied the physical ID/list/UUID into CUDA_SELECT_GPU.
    // In that case CUDA has already applied the mask; select in its new numbering.
    if (requested && *requested && !(visible && std::strcmp(requested, visible) == 0))
    {
      if (!nonnegative_integer(requested, info.ordinal) || info.ordinal >= info.visible_devices)
        throw std::runtime_error("CUDA_SELECT_GPU must be one ordinal in the visible GPU list (starting at 0). "
            "Normally leave it unset; the scheduler's CUDA_VISIBLE_DEVICES is sufficient.");
    }

    check(cudaSetDevice(info.ordinal), "select GPU");
    cudaDeviceProp properties{};
    check(cudaGetDeviceProperties(&properties, info.ordinal), "inspect selected GPU");
    info.major = properties.major;
    info.minor = properties.minor;
    info.memory_bytes = properties.totalGlobalMem;
    info.name = properties.name;
    return info;
#endif
  }
}

void CudaRuntime::prepare_environment()
{
#ifndef _WIN32
  std::lock_guard<std::recursive_mutex> lock(selection_mutex());
  const auto configured = [](const char* name)
  {
    const char* value = std::getenv(name);
    return value != nullptr && *value != '\0';
  };
  if ((configured("SLURM_JOB_ID") || configured("SLURM_JOBID")) &&
      configured("CUDA_VISIBLE_DEVICES") && std::getenv("CUDA_DEVICE_ORDER") == nullptr)
  {
    // CUDA's default FASTEST_FIRST order may interpret a numeric SLURM mask
    // differently from NVML. Never rewrite the allocation mask or an explicit
    // ordering choice; choose the documented SLURM/NVML default before CUDA init.
    if (::setenv("CUDA_DEVICE_ORDER", "PCI_BUS_ID", 0) != 0)
    {
      const int error = errno;
      throw std::runtime_error(std::string("CUDA: cannot set CUDA_DEVICE_ORDER: ") + std::strerror(error));
    }
  }
#endif
}

CudaRuntime::DeviceInfo CudaRuntime::select_device()
{
  std::lock_guard<std::recursive_mutex> lock(selection_mutex());
  // Do not cache CUDA contexts: external solvers may reset them between calls.
  return select_visible_device();
}

std::string CudaRuntime::describe(const DeviceInfo& device)
{
  std::ostringstream text;
  text << "CUDA device: " << device.name << "; visible ordinal " << device.ordinal
       << " of " << device.visible_devices << "; capability sm_" << device.major << device.minor
       << "; memory " << std::fixed << std::setprecision(3)
       << double(device.memory_bytes) / (1024.0 * 1024.0 * 1024.0) << " GiB";
  const char* visible = std::getenv("CUDA_VISIBLE_DEVICES");
  const char* order = std::getenv("CUDA_DEVICE_ORDER");
  text << "; CUDA_VISIBLE_DEVICES=" << (visible ? visible : "<unset>")
       << "; CUDA_DEVICE_ORDER=" << (order ? order : "<unset>") << ".";
  return text.str();
}

struct CudaRuntime::LegacyDeviceScope::State
{
  std::unique_lock<std::recursive_mutex> lock;
  bool had_previous;
  std::string previous;
  DeviceInfo info;

  State() : lock(selection_mutex())
  {
    const char* original = std::getenv("CUDA_SELECT_GPU");
    had_previous = original != nullptr;
    if (original) previous = original;
    info = select_visible_device();
    const auto ordinal = std::to_string(info.ordinal);
    if (set_legacy_device(ordinal.c_str()) != 0)
      throw std::runtime_error("CUDA: cannot set the legacy solver GPU selection.");
  }

  ~State()
  {
    if (set_legacy_device(had_previous ? previous.c_str() : nullptr) != 0)
      std::fputs("WARNING: CUDA: cannot restore CUDA_SELECT_GPU after the external solver.\n", stderr);
  }
};

CudaRuntime::LegacyDeviceScope::LegacyDeviceScope() : _state(new State) {}
CudaRuntime::LegacyDeviceScope::~LegacyDeviceScope() = default;

const CudaRuntime::DeviceInfo& CudaRuntime::LegacyDeviceScope::device() const
{
  return _state->info;
}
