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
 * \file KpmMomentFile.h
 * \brief Cache record types and cache-writer ownership.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_MOMENT_FILE_H
#define TC_KPM_MOMENT_FILE_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <cerrno>
#include <fcntl.h>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

namespace kpm
{
  using MomentKey = std::array<std::int64_t, 7>;

  class Fingerprint
  {
    public:
      void append(const void* data, std::size_t count)
      {
        const auto* bytes = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < count; ++i)
        {
          _value ^= bytes[i];
          _value *= UINT64_C(1099511628211);
        }
      }

      template <typename T>
      void add(const T& value)
      {
        append(&value, sizeof(value));
      }

      std::uint64_t value() const { return _value; }

    private:
      std::uint64_t _value = UINT64_C(14695981039346656037);
  };

  struct MomentFileConfig
  {
    std::uint64_t system;
    std::int32_t seed;
    std::int32_t lanczos_steps;
    std::int32_t colored_probes;
    std::int32_t orders;
    std::int32_t probes;
    std::int32_t backend;
    std::int32_t dimension;
  };

  struct MomentFileRecord
  {
    // Runtime metadata serialized in the checksummed scalar payload.
    std::int32_t probe_count = 0;
    std::uint64_t hamiltonian = 0;
    double center = 0.0;
    double half_width = 0.0;
    std::int32_t dimension = 0;
    std::array<double, 3> folded_k{
      std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(),
      std::numeric_limits<double>::quiet_NaN()
    };

    bool has_coordinates() const { return std::isfinite(folded_k[0]); }
  };

  template <typename T>
  void write_cache_value(std::ostream& out, const T& value)
  {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
  }

  template <typename T>
  void read_cache_value(std::istream& in, T& value)
  {
    if (!in.read(reinterpret_cast<char*>(&value), sizeof(value)))
      throw std::runtime_error("truncated cache file");
  }

  inline constexpr std::uint32_t moment_byte_order = 0x01020304;

  // Keep optional cache I/O failures separate from invalid data or invariants.
  class CacheIoError : public std::runtime_error
  {
    public:
      CacheIoError(const std::string& operation, const std::string& path, int error)
        : std::runtime_error("Cannot " + operation + " KPM cache '" + path + "': " +
            (error ? std::strerror(error) : "stream I/O failure") + ".") {}
  };

  // Serialize writers sharing an output directory, including the read/copy
  // phase of append. The lock file has a stable inode across cache renames.
  class MomentFileLock
  {
    public:
      explicit MomentFileLock(const std::string& path)
      {
        _fd = ::open(path.c_str(), O_CREAT | O_RDWR, 0600);
        if (_fd < 0)
          throw CacheIoError("open lock for", path, errno);
        struct flock lock{};
        lock.l_type = F_WRLCK;
        lock.l_whence = SEEK_SET;
        int status;
        do
          status = ::fcntl(_fd, F_SETLKW, &lock);
        while (status < 0 && errno == EINTR);
        if (status < 0)
        {
          const int error = errno;
          ::close(_fd);
          throw CacheIoError("lock", path, error);
        }
      }

      ~MomentFileLock() { ::close(_fd); }

      MomentFileLock(const MomentFileLock&) = delete;
      MomentFileLock& operator=(const MomentFileLock&) = delete;

    private:
      int _fd = -1;
  };

  class TemporaryMomentFile
  {
    public:
      explicit TemporaryMomentFile(const std::string& path)
      {
        std::string name = path + ".tmp.XXXXXX";
        const int fd = ::mkstemp(name.data());
        if (fd < 0)
          throw CacheIoError("create a temporary file beside", path, errno);
        ::close(fd);
        _name = std::move(name);
      }

      ~TemporaryMomentFile()
      {
        if (!_name.empty())
          std::remove(_name.c_str());
      }

      TemporaryMomentFile(const TemporaryMomentFile&) = delete;
      TemporaryMomentFile& operator=(const TemporaryMomentFile&) = delete;
      const std::string& path() const { return _name; }

      void install(const std::string& destination)
      {
        if (std::rename(_name.c_str(), destination.c_str()) != 0)
          throw CacheIoError("replace", destination, errno);
        _name.clear();
      }

    private:
      std::string _name;
  };

}

#include "KpmCacheStorage.h"

#endif
