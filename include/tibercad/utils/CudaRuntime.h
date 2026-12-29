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
 * \file CudaRuntime.h
 * \brief Shared CUDA device selection without CUDA SDK types in the API.
 *
 * \note This header is part of the public tiberCAD API.
 *       Used by loadable modules; it exposes no CUDA SDK types.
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
  //! Explicit opt-in before MPI or any library that might initialize CUDA.
  //! Normal startup and select_device do not call this automatically.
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
