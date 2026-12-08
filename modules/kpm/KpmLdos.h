/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_LDOS_H
#define TC_KPM_LDOS_H

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

namespace kpm
{
// Reclaimable file-backed accumulators: no persistent LDOS cache, no array of
// Chebyshev vectors/moments for all atoms. Unlink immediately for exception safety.
class LdosBuffer
{
  public:
    LdosBuffer(const std::string& directory, std::size_t rows, std::size_t columns,
        const std::string& context = "LDOS")
    {
      const std::string label = "KPM " + context;
      const auto limit = std::min<std::uintmax_t>(std::numeric_limits<std::size_t>::max(),
          std::numeric_limits<off_t>::max());
      if (columns && rows > limit / sizeof(double) / columns)
        throw std::runtime_error(label + " intermediate exceeds the file size limit.");
      _bytes = rows * columns * sizeof(double);
      if (!_bytes) return;
      std::string name = directory + "/.kpm_ldos_XXXXXX";
      std::vector<char> path(name.begin(), name.end());
      path.push_back(0);
      const int fd = ::mkstemp(path.data());
      if (fd < 0) throw std::runtime_error("Cannot create " + label + " temporary file: " + std::string(std::strerror(errno)));
      ::unlink(path.data());
#ifdef __linux__
      const int allocation = ::posix_fallocate(fd, 0, static_cast<off_t>(_bytes));
#else
      const int allocation = ::ftruncate(fd, static_cast<off_t>(_bytes)) == 0 ? 0 : errno;
#endif
      if (allocation)
      {
        ::close(fd);
        throw std::runtime_error("Cannot reserve " + label + " temporary storage: " + std::string(std::strerror(allocation)));
      }
      void* mapping = ::mmap(nullptr, _bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
      const int failure = errno;
      ::close(fd);
      if (mapping == MAP_FAILED)
        throw std::runtime_error("Cannot map " + label + " temporary storage: " + std::string(std::strerror(failure)));
      _data = static_cast<double*>(mapping);
    }
    ~LdosBuffer() { if (_data) ::munmap(_data, _bytes); }
    LdosBuffer(const LdosBuffer&) = delete;
    LdosBuffer& operator=(const LdosBuffer&) = delete;
    double* data() { return _data; }
    double& operator[](std::size_t index) { return _data[index]; }
  private:
    double* _data = nullptr;
    std::size_t _bytes = 0;
};
}
#endif
