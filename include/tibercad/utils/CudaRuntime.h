/*
 * This file is part of tiberCAD.
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */
#ifndef TC_CUDA_RUNTIME_H
#define TC_CUDA_RUNTIME_H

#include <cstdint>
#include <memory>
#include <string>

// This public interface deliberately exposes no CUDA SDK types.
namespace CudaRuntime
{
  struct DeviceInfo
  {
    int ordinal = -1;
    int visible_devices = 0;
    int major = 0;
    int minor = 0;
    std::uint64_t memory_bytes = 0;
    std::string name;
  };

  //! Match SLURM/NVML device ordering when the user has not selected an order.
  //! Call before MPI or any other library that might initialize CUDA.
  //! This function makes no CUDA calls and is also available in CPU-only builds.
  void prepare_environment();

  //! Select within CUDA's visible devices; local MPI ranks share them cyclically.
  //! CUDA_SELECT_GPU, when explicitly set, overrides automatic selection.
  //! Throws std::runtime_error if CUDA is unavailable or selection fails.
  DeviceInfo select_device();
  std::string describe(const DeviceInfo& device);

  //! Compatibility bridge for external solvers that read CUDA_SELECT_GPU.
  //! It changes no library sources and restores the original environment.
  //! The process-wide environment change is serialized for the scope's lifetime.
  class LegacyDeviceScope
  {
    public:
      LegacyDeviceScope();
      ~LegacyDeviceScope();
      LegacyDeviceScope(const LegacyDeviceScope&) = delete;
      LegacyDeviceScope& operator=(const LegacyDeviceScope&) = delete;

      const DeviceInfo& device() const;

    private:
      struct State;
      std::unique_ptr<State> _state;
  };
}

#endif
