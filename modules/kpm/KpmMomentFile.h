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

  // The byte-order marker rejects files using a different native representation.
  inline constexpr std::array<char, 8> legacy_moment_magic{'T', 'C', 'K', 'P', 'M', '0', '0', '1'};
  inline constexpr std::array<char, 8> compact_v2_magic{'T', 'C', 'K', 'P', 'M', '0', '0', '2'};
  inline constexpr std::array<char, 8> moment_magic{'T', 'C', 'K', 'P', 'M', '0', '0', '3'};
  inline constexpr std::uint32_t moment_byte_order = 0x01020304;

  class MomentFileReader
  {
    public:
      void open(const std::string& path, const MomentFileConfig& expected)
      {
        _in.open(path, std::ios::binary);
        if (!_in)
          throw std::runtime_error("cannot open the file");
        _in.seekg(0, std::ios::end);
        const auto end = static_cast<std::streamoff>(_in.tellg());
        if (end < 0)
          throw std::runtime_error("cannot determine the file size");
        _in.seekg(0);
        std::array<char, 8> magic{};
        std::uint32_t byte_order = 0;
        read_cache_value(_in, magic);
        _legacy = magic == legacy_moment_magic;
        const bool current_format = magic == moment_magic;
        if (!_legacy && !current_format && magic != compact_v2_magic)
          throw std::runtime_error("unrecognized cache format or version");
        read_cache_value(_in, byte_order);
        if (byte_order != moment_byte_order)
          throw std::runtime_error("different cache byte order");

        MomentFileConfig actual{};
        read_cache_value(_in, actual.system);
        read_cache_value(_in, actual.seed);
        read_cache_value(_in, actual.lanczos_steps);
        read_cache_value(_in, actual.colored_probes);
        if (actual.system != expected.system)
          throw std::runtime_error("Hamiltonian provider or atomic structure changed");
        if (actual.seed != expected.seed)
          throw std::runtime_error("seed changed from " + std::to_string(actual.seed) +
              " to " + std::to_string(expected.seed));
        if (actual.lanczos_steps != expected.lanczos_steps)
          throw std::runtime_error("spectral_bounds or lanczos_steps changed");
        if (actual.colored_probes != expected.colored_probes)
          throw std::runtime_error("probe_mode changed");
        if (!_legacy)
        {
          read_cache_value(_in, actual.orders);
          read_cache_value(_in, actual.probes);
          if (actual.orders != expected.orders)
            throw std::runtime_error("num_moments changed from " + std::to_string(actual.orders) +
                " to " + std::to_string(expected.orders));
          if (actual.probes != expected.probes)
            throw std::runtime_error("num_random_vectors changed from " + std::to_string(actual.probes) +
                " to " + std::to_string(expected.probes));
        }
        if (current_format)
        {
          read_cache_value(_in, actual.backend);
          read_cache_value(_in, actual.dimension);
          if (actual.backend != expected.backend)
            throw std::runtime_error("backend or gpu_sparse_format changed");
          if (actual.dimension < 1)
            throw std::runtime_error("invalid cached Hamiltonian dimension");
        }

        while (static_cast<std::streamoff>(_in.tellg()) < end)
        {
          IndexedRecord record;
          MomentKey key{};
          read_cache_value(_in, key);
          read_cache_value(_in, record.hamiltonian);
          read_cache_value(_in, record.center);
          read_cache_value(_in, record.half_width);
          record.dimension = actual.dimension;
          if (current_format)
          {
            read_cache_value(_in, record.folded_k);
            if (!std::all_of(record.folded_k.begin(), record.folded_k.end(),
                [&](double component) { return record.has_coordinates() ? std::isfinite(component) : std::isnan(component); }))
              throw std::runtime_error("invalid cached k-point coordinates");
          }
          record.orders = expected.orders;
          if (_legacy)
          {
            read_cache_value(_in, record.orders);
            read_cache_value(_in, record.rows);
            read_cache_value(_in, record.color_period);
          }
          read_cache_value(_in, record.checksum);
          record.payload = _in.tellg();
          if (!std::isfinite(record.center) || !std::isfinite(record.half_width) || record.half_width <= 0 ||
              record.orders < 2 || record.rows < 1 || record.color_period < 1 ||
              record.rows % record.color_period != 0)
            throw std::runtime_error("invalid cache record");
          const auto count = std::uint64_t(record.orders) * record.rows;
          if (record.payload < 0 || record.payload > end ||
              count > std::uint64_t(end - record.payload) / sizeof(double))
            throw std::runtime_error("truncated moment payload");
          if (!_index.emplace(key, record).second)
            throw std::runtime_error("duplicate k-point record");
          _in.seekg(static_cast<std::streamoff>(count * sizeof(double)), std::ios::cur);
          if (!_in)
            throw std::runtime_error("could not index the file");
        }
      }

      const MomentFileRecord* find(const MomentKey& key) const
      {
        const auto it = _index.find(key);
        return it == _index.end() ? nullptr : &it->second;
      }

      std::size_t size() const { return _index.size(); }
      template <typename Operation>
      void for_each_record(const Operation& operation) const
      {
        for (const auto& [key, record] : _index)
          operation(key, static_cast<const MomentFileRecord&>(record));
      }

      std::string incompatibility(const MomentKey& key, const MomentFileConfig& expected) const
      {
        if (!_legacy)
          return {};
        const auto& record = _index.at(key);
        if (record.orders != expected.orders)
          return "num_moments changed from " + std::to_string(record.orders) +
              " to " + std::to_string(expected.orders);
        const auto probes = (std::int64_t(1) + (expected.probes - 1) / record.color_period) * record.color_period;
        if (record.rows != probes)
          return "effective num_random_vectors changed from " + std::to_string(record.rows) +
              " to " + std::to_string(probes);
        return {};
      }

      // Each compact record has one mean vector. Legacy records can be
      // condensed without retaining all of their probe vectors in memory.
      void read(const MomentKey& key, std::vector<double>& moments)
      {
        const auto& record = _index.at(key);
        _in.seekg(record.payload);
        const auto bytes = static_cast<std::streamsize>(std::uint64_t(record.orders) * sizeof(double));
        Fingerprint check;
        moments.resize(record.orders);
        const auto read_row = [&](std::vector<double>& row)
        {
          if (!_in.read(reinterpret_cast<char*>(row.data()), bytes))
            throw std::runtime_error("truncated moment payload");
          check.append(row.data(), row.size() * sizeof(double));
        };

        read_row(moments);
        if (record.rows > 1)
        {
          const double trace = moments.front();
          std::vector<double> row(record.orders);
          for (int probe = 1; probe < record.rows; ++probe)
          {
            read_row(row);
            for (int order = 0; order < record.orders; ++order)
              moments[order] += row[order];
          }
          for (auto& coefficient : moments)
            coefficient /= record.rows;
          moments.front() = trace;
        }
        if (check.value() != record.checksum)
          throw std::runtime_error("moment checksum mismatch");
        if (!std::all_of(moments.begin(), moments.end(), [](double value) { return std::isfinite(value); }))
          throw std::runtime_error("non-finite cached moment");
      }

      void close()
      {
        _in.close();
        _index.clear();
      }

    private:
      struct IndexedRecord : MomentFileRecord
      {
        std::uint64_t checksum = 0;
        std::streamoff payload = 0;
        std::int32_t orders = 0;
        std::int32_t rows = 1;
        std::int32_t color_period = 1;
      };

      bool _legacy = false;
      std::ifstream _in;
      std::map<MomentKey, IndexedRecord> _index;
  };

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

  class MomentFileWriter
  {
    public:
      // Space for the compact v3 staging file, excluding any existing cache.
      static std::uint64_t bytes_for_records(const MomentFileConfig& config, std::uint64_t count)
      {
        constexpr std::uint64_t header = sizeof(moment_magic) + sizeof(moment_byte_order) +
            sizeof(std::uint64_t) + 7 * sizeof(std::int32_t);
        constexpr std::uint64_t metadata = sizeof(MomentKey) + 2 * sizeof(std::uint64_t) +
            2 * sizeof(double) + sizeof(std::array<double, 3>);
        if (config.orders < 1)
          throw std::runtime_error("Invalid KPM cache moment count.");
        const auto record = metadata + std::uint64_t(config.orders) * sizeof(double);
        if (count > (std::numeric_limits<std::uint64_t>::max() - header) / record)
          throw std::runtime_error("KPM cache size exceeds the integer range.");
        return header + count * record;
      }

      MomentFileWriter(const std::string& path, const MomentFileConfig& config)
        : _path(path), _orders(config.orders), _dimension(config.dimension), _working(path)
      {
        errno = 0;
        _out.open(_working.path(), std::ios::binary);
        if (!_out)
          throw CacheIoError("open temporary file for", _path, errno);
        errno = 0;
        write_cache_value(_out, moment_magic);
        write_cache_value(_out, moment_byte_order);
        write_cache_value(_out, config.system);
        write_cache_value(_out, config.seed);
        write_cache_value(_out, config.lanczos_steps);
        write_cache_value(_out, config.colored_probes);
        write_cache_value(_out, config.orders);
        write_cache_value(_out, config.probes);
        write_cache_value(_out, config.backend);
        write_cache_value(_out, config.dimension);
        if (!_out)
          throw CacheIoError("initialize", _path, errno);
      }

      void append(const MomentKey& key, const MomentFileRecord& record, const std::vector<double>& moments)
      {
        if (moments.size() != static_cast<std::size_t>(_orders))
          throw std::runtime_error("Invalid KPM cache moment count.");
        if (record.dimension != _dimension)
          throw std::runtime_error("Hamiltonian dimension changed while writing the KPM cache.");
        Fingerprint check;
        const auto bytes = moments.size() * sizeof(double);
        check.append(moments.data(), bytes);
        errno = 0;
        write_cache_value(_out, key);
        write_cache_value(_out, record.hamiltonian);
        write_cache_value(_out, record.center);
        write_cache_value(_out, record.half_width);
        write_cache_value(_out, record.folded_k);
        write_cache_value(_out, check.value());
        _out.write(reinterpret_cast<const char*>(moments.data()), static_cast<std::streamsize>(bytes));
        if (!_out)
          throw CacheIoError("write", _path, errno);
      }

      void checkpoint(bool last)
      {
        errno = 0;
        _out.flush();
        if (!_out)
          throw CacheIoError("flush", _path, errno);
        if (last)
        {
          errno = 0;
          _out.close();
          if (!_out)
            throw CacheIoError("close", _path, errno);
          _working.install(_path);
          return;
        }

        // Publish an atomic snapshot while keeping the open file for the next output.
        TemporaryMomentFile snapshot(_path);
        errno = 0;
        std::ifstream from(_working.path(), std::ios::binary);
        if (!from)
          throw CacheIoError("open snapshot source for", _path, errno);
        errno = 0;
        std::ofstream to(snapshot.path(), std::ios::binary);
        if (!to)
          throw CacheIoError("open snapshot destination for", _path, errno);
        errno = 0;
        to << from.rdbuf();
        if (!from || !to)
          throw CacheIoError("copy", _path, errno);
        errno = 0;
        to.close();
        if (!to)
          throw CacheIoError("close snapshot for", _path, errno);
        snapshot.install(_path);
      }

    private:
      std::string _path;
      int _orders;
      int _dimension;
      TemporaryMomentFile _working;
      std::ofstream _out;
  };
}

#endif
