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
 * \file Kpm.cpp
 * \brief KPM module configuration, provider access and spectral workflows.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include <cstdint>

#include "Kpm.h"
#include "KpmProbeStats.h"

#include "KpmLdos.h"
#include "KpmLogging.h"
#include "KpmTiming.h"
#include "KpmOptions.h"
#include "KpmParallelMoments.h"
#include "KpmKQueue.h"
#include "KpmCpuKQueue.h"
#include "KpmThreadScope.h"

#include "tibercad/atomistic/AtomisticStructure.h"
#include "tibercad/atomistic/BulkCrystal.h"
#include "tibercad/base/Device.h"
#include "tibercad/base/TiberCad.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SolveFailedException.h"
#include "tibercad/io/Messages.h"
#include "tibercad/kintegration/Kspace.h"
#include "tibercad/kintegration/KspaceIntegration.h"
#include "tibercad/module/SimulationEnvironment.h"
#include "tibercad/module/TiberModule.h"
#include "tibercad/physics/Material.h"
#include "tibercad/physics/schroedinger/EigenvalueProblem.h"
#include "tibercad/utils/Utils.h"
#include "tibercad/utils/CudaRuntime.h"

#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/mesh_tools.h"
#include "libmesh/parallel.h"
#include "libmesh/tensor_value.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <set>
#include <stdexcept>
#include <tuple>
#include <random>
#include <utility>

#include <fcntl.h>
#include <unistd.h>
#include <mpi.h>
#ifdef __linux__
#include <sched.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
  void kpm_flush_fortran_output();

  int kpm_check_cuda(char* error, int error_size);
  void kpm_release_operator();
  int kpm_set_worker_device(int ordinal);
  int kpm_device_identity(char* identity, int size);

  int kpm_compute_moments(int n, int nnz, int* row_ptr, int* column,
      libMesh::Complex* values, int num_moments, int num_probes,
      int projections, const std::int64_t* seeds, std::int64_t bounds_seed,
      double* center, double* half_width, double* moments,
      int use_cuda, int cpu_parallel, char* error, int error_size, int groups, const int* group,
      const libMesh::Complex* phase, int orbitals_per_atom, double norm_squared,
      int lanczos_steps, int color_period, const int* color, int block_size, int prepared, int gpu_devices,
      double fixed_center, double fixed_width);

  int kpm_reconstruct_dos(int num_moments, const double* moments, double center,
      double half_width, int num_energies, const double* energies, double* dos, double* idos);

  int kpm_reconstruct_jackson(int num_moments, const double* moments, double center,
      double half_width, int num_energies, const double* energies, double* dos, double* idos, int mode);

  int kpm_sample_idos(int num_moments, const double* moments, double center, double half_width,
      int num_energies, const double* energies, double* idos);

  int kpm_spectral_quantiles(int num_moments, const double* moments, double center, double half_width,
      int num_quantiles, int num_gaps, const double* gap_lower, const double* gap_upper,
      double* quantiles, double* masses);

  int kpm_spectral_partition(int num_moments, const double* moments, double center, double half_width,
      int num_quantiles, int num_gaps, const double* gap_lower, const double* gap_upper, double* edges);

  void kpm_add_projected_tetrahedron_idos(const double* knots, double weight,
      int num_energies, const double* energies, double* idos);

  void kpm_add_tetrahedron_idos(const double* knots, double weight,
      int num_energies, const double* energies, double* idos);
}

namespace
{
  using KpmClock = std::chrono::steady_clock;

  double elapsed_seconds(KpmClock::time_point start)
  {
    return std::chrono::duration<double>(KpmClock::now() - start).count();
  }

  int worker_count(std::size_t jobs)
  {
#ifdef _OPENMP
    return static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(jobs, omp_get_max_threads())));
#else
    (void)jobs;
    return 1;
#endif
  }

#ifdef _OPENMP
  // omp_get_num_procs() may see only the pinned primary thread. Inspect
  // every worker's affinity instead; this reports CPU access, not utilization.
  // Do not cap the team using the primary thread's restricted affinity mask.
  void report_openmp_affinity()
  {
    const int requested = omp_get_max_threads();
    int team_size = 1;
#ifdef __linux__
    std::vector<cpu_set_t> masks(requested);
    std::vector<int> valid(requested, 0);
    for (auto& mask : masks) CPU_ZERO(&mask);
#endif
#pragma omp parallel num_threads(requested)
    {
#pragma omp single
      team_size = omp_get_num_threads();
#ifdef __linux__
      const int worker = omp_get_thread_num();
      valid[worker] = (::sched_getaffinity(0, sizeof(cpu_set_t), &masks[worker]) == 0);
#endif
    }
    std::ostringstream message;
    message << "KPM OpenMP runtime: diagnostic team threads = " << team_size;
#ifdef __linux__
    cpu_set_t combined;
    CPU_ZERO(&combined);
    int smallest = CPU_SETSIZE, largest = 0;
    bool complete = true;
    for (int worker = 0; worker < team_size; ++worker)
    {
      if (!valid[worker]) { complete = false; break; }
      int count = 0;
      for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
        if (CPU_ISSET(cpu, &masks[worker]))
        {
          ++count;
          CPU_SET(cpu, &combined);
        }
      smallest = std::min(smallest, count);
      largest = std::max(largest, count);
    }
    int covered = 0;
    if (complete)
    {
      for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
        if (CPU_ISSET(cpu, &combined)) ++covered;
      message << ", team affinity covers " << covered << " logical CPUs"
          << ", per-thread affinity CPUs = " << smallest << ".." << largest;
    }
    else
      message << ", team affinity unavailable (sched_getaffinity failed)";
#endif
    Messages::info(message.str());
#ifdef __linux__
    if (complete && covered > 0 && team_size > covered)
      Messages::info("WARNING: KPM OpenMP team has more threads than logical CPUs in its combined affinity; "
          "check SLURM/MPI binding and OpenMP affinity settings.");
#endif
  }
#endif

  // Jobs are independent. Propagate worker exceptions outside the OpenMP team.
  template <typename Operation>
  void parallel_jobs(std::size_t count, int workers, const Operation& operation)
  {
    std::exception_ptr failure;
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
    for (std::size_t i = 0; i < count; ++i)
    {
      try
      {
        int worker = 0;
#ifdef _OPENMP
        worker = omp_get_thread_num();
#endif
        operation(i, worker);
      }
      catch (...)
      {
#pragma omp critical(kpm_worker_exception)
        {
          if (!failure)
            failure = std::current_exception();
        }
      }
    }
    if (failure)
      std::rethrow_exception(failure);
  }

  // Assembly calls can write directly to stdout from C++ and Fortran.
  class QuietOutput
  {
    public:
      QuietOutput()
      {
        if (Messages::interactive() || Messages::stop_on_warning())
          return;

        flush();
        _stdout = ::dup(STDOUT_FILENO);
        if (_stdout < 0)
          return;

#ifdef _WIN32
        const char* sink = "NUL";
#else
        const char* sink = "/dev/null";
#endif
        _sink = ::open(sink, O_WRONLY);
        if (_sink < 0 || !redirect(_sink))
        {
          if (_sink >= 0)
            ::close(_sink);
          ::close(_stdout);
          _stdout = -1;
        }
      }

      ~QuietOutput()
      {
        if (_stdout < 0)
          return;

        flush();
        if (!redirect(_stdout))
          std::perror("KPM: restoring stdout");
        ::close(_stdout);
        ::close(_sink);
      }

      QuietOutput(const QuietOutput&) = delete;
      QuietOutput& operator=(const QuietOutput&) = delete;

    private:
      static void flush()
      {
        std::cout.flush();
        std::fflush(stdout);
        kpm_flush_fortran_output();
      }

      static bool redirect(int fd)
      {
        int result;
        do
          result = ::dup2(fd, STDOUT_FILENO);
        while (result < 0 && errno == EINTR);

        return result >= 0;
      }

      int _stdout = -1;
      int _sink = -1;
  };

  std::string k_point_header(const libMesh::Point& scaled, std::size_t index,
      std::size_t total = 0)
  {
    std::ostringstream header;
    header << "Processing k-point (" << scaled(0) << ", "
           << scaled(1) << ", " << scaled(2) << ") (" << index;
    if (total != 0)
      header << "/" << total;
    header << ")";
    return header.str();
  }

  int prepare_csr(int dimension, std::vector<int>& rows, std::vector<int>& columns,
      const std::vector<libMesh::Complex>& values)
  {
    if (rows.size() != static_cast<std::size_t>(dimension) + 1)
      throw SolveFailedException("KPM requires the provider to export a complete CSR Hamiltonian.");

    const int base = rows.front();
    if ((base != 0 && base != 1) || rows.back() < base ||
        !std::is_sorted(rows.begin(), rows.end()))
      throw SolveFailedException("Invalid CSR row offsets from the Hamiltonian provider.");

    const int nonzeros = rows.back() - base;
    if (nonzeros == std::numeric_limits<int>::max() ||
        static_cast<std::size_t>(nonzeros) > std::min(columns.size(), values.size()))
      throw SolveFailedException("CSR row offsets exceed the Hamiltonian storage.");

    for (int i = 0; i < nonzeros; ++i)
    {
      if (columns[i] < base || columns[i] - base >= dimension)
        throw SolveFailedException("Invalid CSR column index from the Hamiltonian provider.");
    }

    // UPTIGHT exports one-based CSR, whereas the FEM providers export zero-based CSR.
    if (base == 0)
    {
      for (auto& offset : rows)
        ++offset;
      for (int i = 0; i < nonzeros; ++i)
        ++columns[i];
    }

    return nonzeros;
  }

  // Greedy distance-one coloring of the orbital adjacency graph.
  int color_orbitals(const std::vector<int>& rows, const std::vector<int>& columns,
      const std::vector<libMesh::Complex>& values, std::vector<int>& colors)
  {
    const int n = static_cast<int>(rows.size() - 1);
    bool has_lower = false;
    bool has_upper = false;
    for (int row = 0; row < n; ++row)
      for (int i = rows[row] - 1; i < rows[row + 1] - 1; ++i)
      {
        if (values[i] == libMesh::Complex{})
          continue;
        has_lower |= columns[i] - 1 < row;
        has_upper |= columns[i] - 1 > row;
      }

    // Visit columns first for an upper-triangular export. For a full
    // Hermitian export the earlier neighbors are already present in each row.
    const bool backwards = has_upper && !has_lower;
    colors.assign(n, -1);
    std::vector<int> forbidden(n, -1);
    int color_count = 0;
    for (int order = 0; order < n; ++order)
    {
      const int row = backwards ? n - 1 - order : order;
      for (int i = rows[row] - 1; i < rows[row + 1] - 1; ++i)
      {
        const int neighbor = colors[columns[i] - 1];
        if (neighbor >= 0 && values[i] != libMesh::Complex{})
          forbidden[neighbor] = order;
      }
      int color = 0;
      while (color < color_count && forbidden[color] == order)
        ++color;
      colors[row] = color;
      color_count = std::max(color_count, color + 1);
    }
    return color_count;
  }

  constexpr double moment_key_scale = 1e10;
  constexpr double unfolding_coordinate_tolerance = 1e-10;

  kpm::MomentKey moment_key(const libMesh::Point& point, const libMesh::Point& folded,
      double cells, bool time_reversed)
  {
    // All coordinates are Cartesian in nm^-1. Round only to remove grid/path roundoff.
    kpm::MomentKey key{};
    for (int axis = 0; axis < 3; ++axis)
    {
      key[axis] = std::llround(moment_key_scale * point(axis));
      key[axis + 3] = std::llround(moment_key_scale * folded(axis));
    }
    // Keep distinct cache entries and probe streams for opposite projector phases.
    key[6] = std::llround(time_reversed ? -cells : cells);
    return key;
  }

  std::int64_t moment_seed(int seed, const kpm::MomentKey& key)
  {
    kpm::Fingerprint hash;
    hash.add(seed);
    hash.add(key);
    return static_cast<std::int64_t>(1 + (hash.value() & UINT64_C(0x3fffffffffffffff)));
  }

  std::string moment_point_name(const libMesh::Point& point)
  {
    std::ostringstream name;
    name << std::setprecision(12) << '(' << point(0) << ", " << point(1) << ", " << point(2) << ") nm^-1";
    return name.str();
  }

  // Match EigenvalueProblem::compute_dispersion, including its mesh test
  // and its choice of representative for a folded point.
  class UnfoldingZone
  {
    public:
      explicit UnfoldingZone(Kspace& space)
        : _space(space), _mesh(*space.get_k_mesh()), _box(libMesh::MeshTools::create_bounding_box(_mesh))
      {
        _box.max() += libMesh::Point(1e-2, 1e-2, 1e-2);
        _box.min() -= libMesh::Point(1e-2, 1e-2, 1e-2);
      }

      double reference_diameter() const { return 2.0 * _box.max().norm(); }

      bool contains_equivalent(const libMesh::Point& k)
      {
        _space.equivalent_points(k, _equivalents, false);
        for (const auto& equivalent : _equivalents)
        {
          if (!_box.contains_point(equivalent))
            continue;
          for (unsigned int i = 0; i < _mesh.n_elem(); ++i)
            if (_mesh.elem_ptr(i)->close_to_point(equivalent, 1e-3))
              return true;
        }
        return false;
      }

    private:
      Kspace& _space;
      const libMesh::MeshBase& _mesh;
      libMesh::BoundingBox _box;
      std::vector<libMesh::Point> _equivalents;
  };

  ModelOptions unfolding_mesh_options(ModelOptions options, const char* output)
  {
    options.delete_option("k-path");
    options.delete_option("k_path");
    options.set_option("number_of_nodes", 2);
    if (options.find_option(output))
      options.set_option("write_k_mesh", options.get_option(output, std::string()));
    return options;
  }

  std::vector<libMesh::Point> unfolding_vectors(Kspace& supercell,
      Kspace& reference, const libMesh::RealTensor& inverse_transform)
  {
    using libMesh::Point;
    UnfoldingZone zone(reference);
    const double diameter = zone.reference_diameter();
    libMesh::RealVectorValue a, b, c;
    supercell.get_basis(a, b, c);
    const auto limit = [&](double norm)
    {
      const double bound = std::ceil(0.5 * diameter / norm + 1);
      if (!(bound > 0) || bound >= std::numeric_limits<int>::max())
        throw SolveFailedException("KPM unfolding could not enumerate supercell reciprocal translations.");
      return static_cast<int>(bound);
    };
    const int na = limit(a.norm()), nb = limit(b.norm()), nc = limit(c.norm());
    std::vector<Point> vectors, reference_coordinates;
    for (int i = -na; i < na; ++i)
      for (int j = -nb; j < nb; ++j)
        for (int l = -nc; l < nc; ++l)
        {
          Point g(i, j, l);
          supercell.transform_point(g);
          if (g.norm() >= diameter)
            continue;
          Point p(inverse_transform * g);
          if (!zone.contains_equivalent(p))
            continue;
          reference.inverse_transform(p);
          vectors.push_back(g);
          reference_coordinates.push_back(p);
        }

    const std::array<Point, 13> star{
      Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 1),
      Point(1, 1, 0), Point(0, 1, 1), Point(1, 0, 1),
      Point(1, -1, 0), Point(0, 1, -1), Point(1, 0, -1),
      Point(-1, 1, 1), Point(1, -1, 1), Point(1, 1, -1), Point(1, 1, 1)
    };

    std::vector<bool> duplicate(vectors.size(), false);
    for (std::size_t i = 0; i < vectors.size(); ++i)
    {
      if (duplicate[i])
        continue;
      const auto& p = reference_coordinates[i];
      for (std::size_t j = 0; j < vectors.size(); ++j)
      {
        if (i == j || duplicate[j])
          continue;
        const auto& q = reference_coordinates[j];
        duplicate[j] = p.absolute_fuzzy_equals(q, 1e-3) ||
            std::any_of(star.begin(), star.end(),
                [&](const Point& shift) { return p.absolute_fuzzy_equals(q + shift, 1e-3); });
      }
    }

    std::vector<Point> result;
    for (std::size_t i = 0; i < vectors.size(); ++i)
      if (!duplicate[i])
        result.push_back(vectors[i]);
    return result;
  }

  // If q is the smallest positive integer with q * displacement integral,
  // write q * displacement = p * u where u is a primitive integer vector.
  // On a segment with n intervals, the first repeating node is q*n/gcd(p,n)
  // intervals away. Thus q > n cannot give a repeat within the segment.
  std::int64_t unfolding_period_numerator(const libMesh::Point& displacement, int max_intervals)
  {
    for (std::int64_t denominator = 1; denominator <= max_intervals; ++denominator)
    {
      std::int64_t numerator = 0;
      bool commensurate = true;
      for (unsigned int axis = 0; axis < 3; ++axis)
      {
        const double scaled = displacement(axis) * denominator;
        const double rounded = std::round(scaled);
        if (!std::isfinite(rounded) || std::abs(rounded) >= std::numeric_limits<std::int64_t>::max() ||
            std::abs(scaled - rounded) > 1e-8 * denominator)
        {
          commensurate = false;
          break;
        }
        numerator = std::gcd(numerator, static_cast<std::int64_t>(rounded));
      }
      if (commensurate)
        return numerator;
    }
    return 0;
  }

  struct UnfoldingCoverage
  {
    std::vector<libMesh::Point> endpoints;
    std::int64_t intervals = 1;
  };

  // Continued fractions recover a uniform-grid denominator without a linear
  // scan up to the number of requested nodes.
  std::int64_t unfolding_endpoint_denominator(double parameter, double tolerance)
  {
    const std::int64_t limit = std::numeric_limits<int>::max() - 1;
    std::int64_t previous_numerator = 0, numerator = 1;
    std::int64_t previous_denominator = 1, denominator = 0;
    double remainder = parameter;
    for (unsigned int step = 0; step < 64; ++step)
    {
      const double integer = std::floor(remainder);
      if (!std::isfinite(integer) || integer > limit ||
          (denominator > 0 && integer > (limit - previous_denominator) / denominator))
        return 0;
      const auto coefficient = static_cast<std::int64_t>(integer);
      const auto next_numerator = coefficient * numerator + previous_numerator;
      const auto next_denominator = coefficient * denominator + previous_denominator;
      if (std::abs(parameter - static_cast<double>(next_numerator) / next_denominator) <= tolerance)
        return next_denominator;
      previous_numerator = numerator;
      numerator = next_numerator;
      previous_denominator = denominator;
      denominator = next_denominator;
      const double fraction = remainder - integer;
      if (!(fraction > 0.0))
        return 0;
      remainder = 1.0 / fraction;
    }
    return 0;
  }

  UnfoldingCoverage unfolding_segment_coverage(Kspace& space, const libMesh::Point& first,
      const libMesh::Point& last, const std::vector<libMesh::Point>& translations)
  {
    const libMesh::Point direction = last - first;
    auto fractional_direction = direction;
    space.inverse_transform(fractional_direction);
    struct Image
    {
      libMesh::Point translation;
      double slope, intercept;
      double begin = -std::numeric_limits<double>::infinity();
    };

    // |first+t*direction-G|^2 has a common quadratic term for all G.
    // The lower envelope of the remaining lines gives every change of
    // reciprocal image, including BZ boundary crossings, in O(N log N).
    std::vector<Image> images;
    images.reserve(translations.size());
    for (const auto& g : translations)
    {
      const libMesh::Point offset = first - g;
      images.push_back({g, 2.0 * (offset * direction), offset * offset});
    }
    std::sort(images.begin(), images.end(), [](const auto& a, const auto& b)
    {
      if (a.slope != b.slope)
        return a.slope > b.slope;
      return a.intercept < b.intercept;
    });

    std::vector<Image> envelope;
    for (auto image : images)
    {
      bool discard = false;
      while (!envelope.empty())
      {
        const auto& previous = envelope.back();
        const double slope_tolerance = 64.0 * std::numeric_limits<double>::epsilon() *
            std::max({1.0, std::abs(image.slope), std::abs(previous.slope)});
        if (std::abs(previous.slope - image.slope) <= slope_tolerance)
        {
          if (image.intercept >= previous.intercept)
          {
            discard = true;
            break;
          }
          envelope.pop_back();
          continue;
        }
        image.begin = (image.intercept - previous.intercept) / (previous.slope - image.slope);
        if (image.begin > previous.begin)
          break;
        envelope.pop_back();
      }
      if (discard)
        continue;
      if (envelope.empty())
        image.begin = -std::numeric_limits<double>::infinity();
      envelope.push_back(image);
    }

    std::vector<double> parameters{0.0, 1.0};
    for (std::size_t i = 0; i < envelope.size(); ++i)
    {
      const auto& image = envelope[i];
      const double lower = std::max(0.0, image.begin);
      const double upper = i + 1 == envelope.size() ? 1.0 : std::min(1.0, envelope[i + 1].begin);
      if (lower > upper)
        continue;
      parameters.push_back(lower);
      parameters.push_back(upper);

      // Include a change of time-reversal representative between BZ
      // crossings. On a radial segment this is the passage through Gamma.
      libMesh::Point offset = first - image.translation;
      space.inverse_transform(offset);
      for (unsigned int axis = 3 - space.dimension(); axis < 3; ++axis)
      {
        const double component = fractional_direction(axis);
        if (std::abs(offset(axis)) <= unfolding_coordinate_tolerance &&
            std::abs(component) <= unfolding_coordinate_tolerance)
          continue;
        if (std::abs(component) > unfolding_coordinate_tolerance)
        {
          const double crossing = -offset(axis) / component;
          if (crossing >= lower && crossing <= upper)
            parameters.push_back(crossing);
        }
        break;
      }
    }

    const double parameter_tolerance = unfolding_coordinate_tolerance /
        std::max(1.0, fractional_direction.norm());
    const auto equivalent = [&](libMesh::Point difference)
    {
      for (unsigned int axis = 3 - space.dimension(); axis < 3; ++axis)
        difference(axis) -= std::round(difference(axis));
      return difference.absolute_fuzzy_equals(libMesh::Point(), unfolding_coordinate_tolerance);
    };

    UnfoldingCoverage coverage;
    for (const auto parameter : parameters)
    {
      libMesh::Point endpoint = first + direction * parameter;
      space.inverse_transform(endpoint);
      if (std::any_of(coverage.endpoints.begin(), coverage.endpoints.end(), [&](const auto& point)
          { return equivalent(endpoint - point) || equivalent(endpoint + point); }))
        continue;

      const auto denominator = unfolding_endpoint_denominator(parameter, parameter_tolerance);
      const auto factor = denominator > 0 ? denominator / std::gcd(coverage.intervals, denominator) : 0;
      if (factor == 0 || coverage.intervals > (std::numeric_limits<int>::max() - 1) / factor)
        throw SolveFailedException("KPM cannot include all folded segment endpoints in a supported uniform k-grid.");
      coverage.intervals *= factor;
      coverage.endpoints.push_back(endpoint);
    }
    return coverage;
  }

  // Order proposals by family, then by change from the requested resolution.
  // Each trial is checked for folded endpoint coverage before cost and reuse.
  using UnfoldingNodeChoices = std::set<std::tuple<bool, int, int>>;

  UnfoldingNodeChoices unfolding_node_candidates(const libMesh::Point& displacement, int requested,
      std::int64_t coverage_intervals)
  {
    const std::int64_t target = requested - 1;
    auto upper = std::min<std::int64_t>(2 * target, std::numeric_limits<int>::max() - 1);
    auto numerator = unfolding_period_numerator(displacement, static_cast<int>(upper));
    numerator = std::max<std::int64_t>(1, numerator);
    const auto factor = coverage_intervals / std::gcd(numerator, coverage_intervals);
    if (numerator > (std::numeric_limits<int>::max() - 1) / factor)
      throw SolveFailedException("KPM folded endpoint coverage exceeds the supported uniform k-grid size.");
    numerator *= factor;
    upper = std::max(upper, numerator);
    std::map<int, bool> fallback_by_nodes;
    const auto add = [&](std::int64_t intervals, bool fallback)
    {
      if (intervals < (target + 1) / 2 || intervals > upper || (fallback && intervals == target))
        return;
      const int count = static_cast<int>(intervals + 1);
      const auto inserted = fallback_by_nodes.emplace(count, fallback);
      if (!fallback)
        inserted.first->second = false;
    };

    // The base interval count aligns both the reciprocal period and the
    // folded branch endpoints. Bisection preserves all those endpoints.
    for (std::int64_t n = 1; n <= upper; n *= 2)
      add(n, true);
    for (auto n = numerator; n > 0 && n <= upper; n *= 2)
      add(n, false);

    // Coarse divisors and nearby aligned multiples also support odd repeat
    // counts and segments that span only part of a reciprocal period.
    const auto add_divisor = [&](std::int64_t divisor)
    {
      if (divisor > upper)
        return;
      add(divisor, false);
      const auto lower = (target - 1) / divisor * divisor;
      const auto higher = (target / divisor + 1) * divisor;
      add(lower, true);
      add(higher, true);
    };
    for (std::int64_t divisor = 1; divisor <= upper && divisor <= numerator / divisor; ++divisor)
      if (numerator % divisor == 0)
      {
        add_divisor(divisor);
        add_divisor(numerator / divisor);
      }
    add(target - 1, true);
    add(target + 1, true);

    UnfoldingNodeChoices choices;
    for (const auto& [count, fallback] : fallback_by_nodes)
      choices.emplace(fallback, std::abs(count - requested), count);
    return choices;
  }

  const char* kpm_error(int status)
  {
    switch (status)
    {
      case 1: return "the Hamiltonian contains invalid entries or has unusable spectral bounds";
      case 2: return "unable to allocate Fortran work arrays";
      case 4: return "CUDA moment expansion failed";
      default: return "non-finite result in the Chebyshev expansion or reconstruction";
    }
  }
}

Kpm::Kpm(const ModelOptions& options)
  : SimulationInterface(options)
{
  is_task(true);
  has_solution_vector(false);

  // The base class consumes the plot option before do_init().
  std::vector<std::string> plots{"dos"};
  if (get_options().find_option("plot"))
  {
    plots.clear();
    get_options().get_option("plot", plots);
  }
  _spectral_first = !plots.empty() && plots.front() == "spectral_function";
  for (const auto& plot : plots)
  {
    if (plot == "dos") { _plot_dos = true; _compute_dos = true; }
    else if (plot == "ldos") { _plot_ldos = true; _compute_ldos = true; }
    else if (plot == "pdos") { _plot_pdos = true; _compute_ldos = true; }
    else if (plot == "ldos_statistics") { _plot_ldos_statistics = true; _compute_ldos = true; }
    else if (plot == "atomic_population") { _plot_population = true; _compute_ldos = true; }
    else if (plot == "atomic_charge") { _plot_charge = true; _compute_ldos = true; }
    else if (plot == "thermodynamics") { _plot_thermodynamics = true; _compute_dos = true; }
    else if (plot == "greens_function") { _plot_greens = true; _compute_dos = true; }
    else if (plot == "local_greens_function") { _plot_local_greens = true; _compute_ldos = true; }
    else if (plot == "optical_transitions") _plot_optical_transitions = true;
    else if (plot == "optical_absorption") _plot_optical_absorption = true;
    else if (plot == "spontaneous_emission") _plot_spontaneous_emission = true;
    else if (plot == "optical_gain") _plot_optical_gain = true;
    else if (plot == "spectral_function")
      _plot_spectral_function = true;
    else
      throw InitFailedException("Unknown KPM plot '" + plot + "'. Use dos, ldos, pdos, atomic_population, atomic_charge, ldos_statistics, thermodynamics, greens_function, local_greens_function, spectral_function, optical_transitions, optical_absorption, spontaneous_emission or optical_gain.");
  }
}

std::size_t
Kpm::compiled_object_size() const
{
  // Deliberately defined out of line in the constructor's translation unit.
  // init_optics() checks this before reading members from its own object file.
  return sizeof(Kpm);
}

const ModelOptions&
Kpm::sampling_options() const
{
  const auto& options = get_options();
  if (const auto* sampling = kpm::option_block(options, "k_integration"))
    return *sampling;
  return options;
}

const ModelOptions&
Kpm::dispersion_options() const
{
  // Match ETB: Dispersion is a module block. Keep its former nested location.
  if (const auto* dispersion = kpm::option_block(get_options(), "Dispersion"))
    return *dispersion;
  if (const auto* dispersion = kpm::option_block(sampling_options(), "Dispersion"))
    return *dispersion;
  throw InitFailedException("KPM spectral_function requires a Dispersion block with a k-path.");
}

void
Kpm::do_init()
{
  int thread_support = MPI_THREAD_SINGLE;
  if (MPI_Query_thread(&thread_support) != MPI_SUCCESS)
    throw InitFailedException("Cannot query MPI thread support for KPM.");
  if (get_communicator().rank() == 0 && thread_support < MPI_THREAD_FUNNELED)
    Messages::info("KPM: MPI provides THREAD_SINGLE; using one OpenMP thread and synchronous execution.");

  const auto& options = get_options();
  const auto solver = kpm::grouped_options(options, "Solver", {
      "num_moments", "num_random_vectors", "seed", "backend", "cpu_parallel",
      "gpu_overlap", "gpu_devices", "gpu_sparse_format", "spectral_bounds",
      "lanczos_steps", "probe_mode", "min_vectors", "max_vectors", "relative_tolerance", "absolute_tolerance"});
  const auto dos = kpm::grouped_options(options, "DOS", {
      "energy_window", "num_energy_points", "tetrahedron", "tetrahedron_window",
      "tetrahedron_quantiles"});
  const auto cache = kpm::grouped_options(options, "cache", {"save_cache", "load_cache_from", "checkpoint_interval"});
  kpm::option_block(options, "LDOS");
  kpm::option_block(options, "optics");
  const auto* integration_options = kpm::option_block(options, "k_integration");
  _gamma_point_calculation = !integration_options ||
      integration_options->get_option("gamma_point_calculation", false);
  const ModelOptions ignored_sampling;
  const auto& sampling = _gamma_point_calculation ? ignored_sampling : sampling_options();
  const auto* path_options = kpm::option_block(options, "Dispersion");
  if (!path_options) path_options = kpm::option_block(sampling, "Dispersion");
  const auto dispersion = kpm::inherited_options(options, path_options, {
      "energy_window", "num_energy_points", "band_edge_peak_threshold"});
  const auto sampling_option = [&](const std::string& key, const auto& fallback)
  {
    return _gamma_point_calculation ? get_option(key, fallback) :
        (sampling.find_option(key) ? sampling.get_option(key, fallback) : get_option(key, fallback));
  };
  const auto has_sampling_option = [&](const std::string& key)
  {
    return sampling.find_option(key) || get_options().find_option(key);
  };

  if (!_gamma_point_calculation && !sampling.find_option("method"))
    throw InitFailedException("KPM k_integration requires an explicit method and grid parameters. "
        "Set method = wedge with number_of_elements, or method = gmp with "
        "min_distance or min_total_kpoints. For Gamma only, set gamma_point_calculation = true.");
  const auto method = !_gamma_point_calculation && get_options().has_submodel("k_integration") ?
      sampling.get_option("method", std::string("wedge")) : std::string("wedge");
  if (method != "wedge" && method != "gmp" && method != "iai")
    throw InitFailedException("KPM k_integration method must be 'wedge', 'gmp' or 'iai' (optical photon spectra).");
  // Module-level IAI selects optical quadrature. Other observables and the
  // automatic-Fermi prepass retain the configured fixed wedge/periodic grid.
  _gmp_sampling = method == "gmp";
  _write_k_mesh = sampling_option("write_k_mesh", false);

  if (_gmp_sampling)
  {
    if (has_sampling_option("number_of_elements"))
      throw InitFailedException("KPM GMP uses min_distance and min_total_kpoints. "
          "Use method = wedge for number_of_elements.");
    if ((!sampling.find_option("min_distance") ||
         sampling.get_option("min_distance", 0.0) <= 0.0) &&
        !sampling.find_option("min_total_kpoints"))
      throw InitFailedException("Set min_distance or min_total_kpoints for KPM GMP.");
    _gmp_options.min_distance = sampling.get_option("min_distance", 0.0);
    _gmp_options.min_total_kpoints = sampling.get_option("min_total_kpoints", 1);
    _gmp_options.symmetry_tolerance = sampling.get_option("symmetry_tolerance", 1e-5);
    if (!std::isfinite(_gmp_options.min_distance) || _gmp_options.min_distance < 0 ||
        _gmp_options.min_total_kpoints < 1 ||
        !std::isfinite(_gmp_options.symmetry_tolerance) || _gmp_options.symmetry_tolerance <= 0)
      throw InitFailedException("Invalid KPM GMP min_distance, min_total_kpoints or symmetry_tolerance.");

    const auto shift = sampling.get_option("shift", std::string("gamma"));
    if (shift != "gamma" && shift != "auto")
      throw InitFailedException("KPM GMP shift must be 'gamma' or 'auto'.");
    _gmp_options.auto_shift = shift == "auto";

    const auto symmetry = sampling.get_option("symmetry", std::string("none"));
    if (symmetry == "none")
      _gmp_options.symmetry = kpm::GridSymmetry::none;
    else if (symmetry == "time_reversal")
      _gmp_options.symmetry = kpm::GridSymmetry::time_reversal;
    else if (symmetry == "crystal")
      _gmp_options.symmetry = kpm::GridSymmetry::crystal;
    else if (symmetry == "crystal_and_time_reversal")
      _gmp_options.symmetry = kpm::GridSymmetry::crystal_and_time_reversal;
    else
      throw InitFailedException("Invalid KPM GMP symmetry. Use none, time_reversal, crystal "
          "or crystal_and_time_reversal.");
  }

  const auto backend = solver.get_option("backend", std::string("cpu"));
  if (backend != "cpu" && backend != "gpu")
    throw InitFailedException("KPM backend must be 'cpu' or 'gpu'.");
  _use_gpu = (backend == "gpu");
  _gpu_overlap = solver.get_option("gpu_overlap", true);
  const auto devices = solver.get_option("gpu_devices", std::string("auto"));
  if (devices == "auto") _gpu_devices = 0;
  else
  {
    std::size_t consumed = 0;
    try { _gpu_devices = std::stoi(devices, &consumed); }
    catch (...) { throw InitFailedException("KPM gpu_devices must be 'auto' or a positive integer."); }
    if (consumed != devices.size() || _gpu_devices < 1)
      throw InitFailedException("KPM gpu_devices must be 'auto' or a positive integer.");
  }

  const auto cpu_parallel = solver.get_option("cpu_parallel", std::string("auto"));
  if (cpu_parallel == "auto")
    _cpu_parallel = CpuParallel::automatic;
  else if (cpu_parallel == "probe")
    _cpu_parallel = CpuParallel::probe;
  else if (cpu_parallel == "block")
    _cpu_parallel = CpuParallel::block;
  else
    throw InitFailedException("KPM cpu_parallel must be 'auto', 'probe' or 'block'.");

  const auto sparse_format = solver.get_option("gpu_sparse_format", std::string("auto"));
  if (sparse_format != "auto" && sparse_format != "csr" && sparse_format != "bsr")
    throw InitFailedException("KPM Solver.gpu_sparse_format must be 'auto', 'csr' or 'bsr'.");
  if (sparse_format == "bsr" && !_use_gpu)
    throw InitFailedException("KPM Solver.gpu_sparse_format = bsr requires backend = gpu.");
  // Automatic packing is restricted to atom-aligned ETB blocks later, and the
  // CUDA core rejects layouts with excessive padding. Other providers use CSR.
  _use_bsr = _use_gpu && sparse_format != "csr";

  const auto bounds = solver.get_option("spectral_bounds", std::string("gershgorin"));
  if (bounds != "gershgorin" && bounds != "lanczos")
    throw InitFailedException("KPM spectral_bounds must be 'gershgorin' or 'lanczos'.");
  _lanczos_steps = 0;
  if (bounds == "lanczos")
  {
    _lanczos_steps = solver.get_option("lanczos_steps", 32);
    if (_lanczos_steps < 2)
      throw InitFailedException("KPM lanczos_steps must be at least two.");
  }

  const auto probes = solver.get_option("probe_mode", std::string("random"));
  if (probes != "random" && probes != "colored")
    throw InitFailedException("KPM probe_mode must be 'random' or 'colored'.");
  _colored_probes = (probes == "colored");

  const auto provider = get_option("hamiltonian", std::string());
  if (provider.empty())
    throw InitFailedException("KPM requires 'hamiltonian' to name a simulation.");

  _hamiltonian = dynamic_cast<EigenvalueProblem*>(find_simulation(provider));
  if (_hamiltonian == nullptr)
    throw InitFailedException("KPM could not find Hamiltonian provider '" + provider + "'.");
  if (!_hamiltonian->is_initialized())
    _hamiltonian->init();

  _num_moments = solver.get_option("num_moments", _num_moments);
  _auto_probes = solver.get_option("num_random_vectors", std::string()) == "auto";
  if (_auto_probes)
  {
    _min_vectors = solver.get_option("min_vectors", 2);
    _max_vectors = solver.get_option("max_vectors", 64);
    _probe_rel = solver.get_option("relative_tolerance", 0.01);
    _probe_abs = solver.get_option("absolute_tolerance", 1e-4);
    if (_min_vectors < 2 || _max_vectors < _min_vectors ||
        !std::isfinite(_probe_rel) || !std::isfinite(_probe_abs) ||
        _probe_rel < 0 || _probe_abs < 0 || (!_probe_rel && !_probe_abs))
      throw InitFailedException("Invalid KPM adaptive probe limits or tolerances.");
  }
  else
    _num_probes = solver.get_option("num_random_vectors", _num_probes);
  _seed = solver.get_option("seed", _seed);
  const auto save_cache = cache.get_option("save_cache", std::string("none"));
  if (save_cache == "none")
    _save_cache = CacheSaveMode::none;
  else if (save_cache == "overwrite")
    _save_cache = CacheSaveMode::overwrite;
  else if (save_cache == "append")
    _save_cache = CacheSaveMode::append;
  else
    throw InitFailedException("KPM save_cache must be 'none', 'overwrite' or 'append'.");
  _checkpoint_interval=cache.get_option("checkpoint_interval",0.0);
  if (cache.find_option("checkpoint_interval") &&
      (!std::isfinite(_checkpoint_interval) || _checkpoint_interval<=0 ||
       !_auto_probes || _save_cache==CacheSaveMode::none))
    throw InitFailedException("checkpoint_interval requires positive seconds, auto DOS and append or overwrite.");
  _load_cache_from = cache.get_option("load_cache_from", std::string());
  if (_num_moments < 2 || _num_probes < 1)
    throw InitFailedException("KPM Solver requires at least two moments and one random vector.");
  if (_seed <= 0)
    throw InitFailedException("KPM seed must be a positive integer.");

  if (get_options().find_option("energy_min") || get_options().find_option("energy_max"))
    throw InitFailedException("Use KPM energy_window = (E_min, E_max) for the energy limits.");
  if (has_sampling_option("k_points_file"))
    throw InitFailedException("KPM builds its k-grid from the k_integration options.");

  const auto read_grid = [](const ModelOptions& input, const std::string& scope)
  {
    EnergyGridOptions grid;
    grid.points = input.get_option("num_energy_points", grid.points);
    if (grid.points < 2)
      throw InitFailedException("KPM " + scope + ".num_energy_points must be at least two.");
    grid.custom = input.find_option("energy_window");
    if (grid.custom)
    {
      std::vector<double> window;
      input.get_option("energy_window", window);
      if (window.size() != 2 || !std::isfinite(window[0]) || !std::isfinite(window[1]) ||
          window[0] >= window[1] || !std::isfinite(window[1] - window[0]))
        throw InitFailedException("KPM " + scope + ".energy_window requires two finite increasing limits in eV.");
      grid.lower = window[0];
      grid.upper = window[1];
    }
    return grid;
  };
  // DOS/LDOS share bins; a path spectrum may request its own output grid.
  // Legacy module-level limits still provide a common fallback to both.
  _density_grid = read_grid(dos, "DOS");
  _spectral_grid = read_grid(dispersion, "Dispersion");

  for (const auto* block : {path_options, kpm::option_block(options, "DOS")})
    if (block && block->find_option("guess_midgap_energy"))
      throw InitFailedException("Declare KPM guess_midgap_energy at module level, outside DOS/Dispersion.");
  if (dos.find_option("tetrahedron_gap_energy") || options.find_option("tetrahedron_gap_energy"))
    throw InitFailedException("Use module-level KPM guess_midgap_energy instead of tetrahedron_gap_energy.");
  _detect_band_gap = options.find_option("guess_midgap_energy");
  if (_detect_band_gap)
  {
    _guess_midgap_energy = options.get_option("guess_midgap_energy", 0.0);
    if (!std::isfinite(_guess_midgap_energy))
      throw InitFailedException("KPM guess_midgap_energy must be finite (eV).");
    _band_edge_peak_threshold = dispersion.get_option("band_edge_peak_threshold", 0.01);
    if (!std::isfinite(_band_edge_peak_threshold) ||
        _band_edge_peak_threshold < 0.0 || _band_edge_peak_threshold >= 1.0)
      throw InitFailedException("KPM band_edge_peak_threshold must be in [0, 1).");
  }

  if (_plot_spectral_function && !sampling.has_submodel("Dispersion") &&
      !get_options().has_submodel("Dispersion"))
    throw InitFailedException("KPM spectral_function requires a Dispersion block with a k-path.");

  // Accept the previous keyword as an opt-in for existing input files.
  const auto* density_options = kpm::option_block(options, "DOS");
  const bool tetrahedron_default = has_sampling_option("tetrahedron_window") ||
      dos.find_option("tetrahedron_window");
  const bool tetrahedron = density_options && density_options->find_option("tetrahedron") ?
      density_options->get_option("tetrahedron", false) :
      sampling_option("tetrahedron", tetrahedron_default);
  _use_tetrahedra = !_gamma_point_calculation && (_compute_dos || _compute_ldos) && tetrahedron;
  if (_auto_probes && (!_plot_dos || _use_tetrahedra || _colored_probes))
    throw InitFailedException("Automatic sampling requires Jackson DOS and random probes.");
  if (_use_tetrahedra)
  {

    if (dos.find_option("tetrahedron_quantiles"))
    {
      _tetrahedron_quantiles = dos.get_option("tetrahedron_quantiles", 0);
      if (_tetrahedron_quantiles < 2)
        throw InitFailedException("KPM tetrahedron_quantiles must be at least two.");
    }
  }

  _atomistic_name = sampling_option("atomistic_structure", std::string());
  if (has_sampling_option("k_grid_density"))
    throw InitFailedException("KPM: use k_integration options in place of k_grid_density.");

  if (!_gamma_point_calculation && !_gmp_sampling)
  {
    if (!sampling.find_option("number_of_elements"))
      throw InitFailedException("KPM k_integration requires number_of_elements = (nx, ny, nz) "
          "for method = wedge or the fixed grid accompanying method = iai. "
          "Supply three positive integers, or set gamma_point_calculation = true.");
    std::vector<int> divisions;
    sampling.get_option("number_of_elements", divisions);
    if (divisions.size() != 3 || std::any_of(divisions.begin(), divisions.end(),
        [](int count) { return count <= 0; }))
      throw InitFailedException("KPM number_of_elements requires three positive integers.");
    std::copy(divisions.begin(), divisions.end(), _number_of_elements.begin());
  }
  init_optics();
  init_observables();
}

const AtomisticStructure*
Kpm::kspace_structure()
{
  const auto* structure = _hamiltonian->get_atomistic_structure();
  if (_hamiltonian->has_environment())
  {
    auto& device = _hamiltonian->get_environment().get_device();
    if (!_atomistic_name.empty())
    {
      if (structure == nullptr || structure->get_name() != _atomistic_name)
        structure = device.get_atomistic_structure(_atomistic_name);
      if (structure == nullptr)
        throw SolveFailedException("Unknown Atomistic structure '" + _atomistic_name + "' for KPM.");
    }
    else if (structure == nullptr)
    {
      auto first = device.atomistic_structures_begin();
      const auto end = device.atomistic_structures_end();
      if (first != end)
      {
        structure = first->second;
        if (++first != end)
          throw SolveFailedException("Set KPM atomistic_structure to an Atomistic block name when the device has multiple structures.");
      }
    }
  }
  else if (!_atomistic_name.empty())
    throw SolveFailedException("KPM cannot look up an Atomistic structure without a device.");
  return structure;
}

ModelOptions
Kpm::provider_kspace_options(const ModelOptions& options)
{
  auto result = _hamiltonian->parse_kspace_options(options);
  result.set_option("stable_reciprocal_basis", true);
  return result;
}

ModelOptions
Kpm::kspace_options(ModelOptions options, std::array<unsigned int, 3>& periodic_axes, bool& atomistic)
{
  options.set_option("stable_reciprocal_basis", true);
  const auto* provider_structure = _hamiltonian->get_atomistic_structure();
  const auto* structure = kspace_structure();
  if (_hamiltonian->has_environment() && structure == provider_structure)
    options = provider_kspace_options(options);

  unsigned int dimension = options.get_option("k_space_dimension", 0u);
  atomistic = (structure != nullptr);
  if (structure != nullptr)
  {
    unsigned int active_axes = 0;
    const auto& lattice = structure->get_lattice_vectors();
    for (unsigned int axis = 0; axis < 3; ++axis)
    {
      if (!structure->is_periodic(axis))
        continue;

      periodic_axes[active_axes++] = axis;
      if (structure != provider_structure)
      {
        // A device structure not attached to the provider needs explicit Kspace vectors in nm.
        const libMesh::RealVectorValue vector = lattice[axis] * 0.1;
        options.set_option("r" + std::to_string(active_axes), vector);
      }
    }
    dimension = active_axes;
  }

  options.set_option("k_space_dimension", dimension);
  return options;
}

std::vector<Kpm::KPoint>
Kpm::build_gmp_grid(std::vector<Tetrahedron>& tetrahedra, bool atom_resolved,
    const std::string& resolved_output)
{
  const bool use_tetrahedra = _use_tetrahedra && resolved_output != "optics" && resolved_output != "population";
  const std::string resolved_label = resolved_output == "ldos" ? "LDOS" : resolved_output;
  // A local copy is essential: LDOS may need more representatives, but must
  // never change the user's DOS grid, shift selection or symmetry reduction.
  auto grid_options = _gmp_options;
  if (atom_resolved)
  {
    if (grid_options.symmetry == kpm::GridSymmetry::crystal)
      grid_options.symmetry = kpm::GridSymmetry::none;
    else if (grid_options.symmetry == kpm::GridSymmetry::crystal_and_time_reversal)
      grid_options.symmetry = kpm::GridSymmetry::time_reversal;
  }
  const auto& comm = _hamiltonian->get_communicator();
  std::vector<double> samples;
  std::string failure;
  if (comm.rank() == 0)
  {
    try
    {
      const auto* structure = kspace_structure();
      if (structure == nullptr || !structure->is_periodic(0) ||
          !structure->is_periodic(1) || !structure->is_periodic(2))
        throw SolveFailedException("KPM GMP requires a fully periodic 3D Atomistic structure.");

      const auto& lattice = structure->get_lattice_vectors();
      const double volume = lattice[0] * lattice[1].cross(lattice[2]);
      if (!std::isfinite(volume) || volume == 0.0)
        throw SolveFailedException("KPM GMP requires a nondegenerate lattice.");
      const double reciprocal_scale = 20.0 * std::acos(-1.0) / volume;
      const std::array<libMesh::RealVectorValue, 3> reciprocal{
        lattice[1].cross(lattice[2]) * reciprocal_scale,
        lattice[2].cross(lattice[0]) * reciprocal_scale,
        lattice[0].cross(lattice[1]) * reciprocal_scale
      };
      kpm::Lattice cell{};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          cell[i][j] = lattice[i](j);

      std::vector<kpm::Site> sites;
      if (grid_options.symmetry == kpm::GridSymmetry::crystal ||
          grid_options.symmetry == kpm::GridSymmetry::crystal_and_time_reversal)
      {
        std::map<std::tuple<Specie, int, int, int>, int> types;
        for (const auto& atom : structure->get_structure_atoms())
        {
          const auto* element = atom.get_elem();
          const auto type = std::make_tuple(atom.get_specie(), int(atom.get_label()),
              int(atom.get_type()), element != nullptr ? int(element->subdomain_id()) : -1);
          const auto id = types.try_emplace(type, static_cast<int>(types.size())).first->second;
          const auto& position = atom.get_position();
          sites.push_back({{position(0), position(1), position(2)}, id});
        }
      }

      const auto grid = kpm::make_gmp_grid(cell, sites, grid_options, use_tetrahedra);
      std::ostringstream summary;
      summary << (atom_resolved ? "KPM " + resolved_label + " GMP grid: " : "KPM GMP grid: ")
              << grid.irreducible_count << " representatives out of "
              << grid.points.size() << " k-points, " << grid.symmetry_count << " symmetry operations, "
              << (grid.shifted ? "shifted" : "Gamma-centered")
              << ", minimum periodic distance " << grid.min_distance << " Angstrom";
      Messages::info(summary.str());

      std::string filename;
      std::ofstream mesh;
      if (_write_k_mesh)
      {
        filename = get_output_directory() + (atom_resolved ? "/kpm_" + resolved_output + "_k_mesh.msh" : "/kpm_k_mesh.msh");
        mesh.open(filename);
        if (!mesh)
          throw SolveFailedException("Cannot open '" + filename + "' for writing.");
        mesh << std::setprecision(16) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
             << "$Nodes\n" << grid.points.size() << '\n';
      }
      samples.reserve(std::size_t(grid.irreducible_count) * 7);
      const double total = grid.points.size();
      const auto cartesian_point = [&](const kpm::Coordinates& k)
      {
        const auto cartesian = reciprocal[0] * k[0] + reciprocal[1] * k[1] + reciprocal[2] * k[2];
        return libMesh::Point(cartesian(0), cartesian(1), cartesian(2));
      };
      for (std::size_t i = 0; i < grid.points.size(); ++i)
      {
        const auto& point = grid.points[i];
        const auto& k = point.fractional;
        const auto cartesian = cartesian_point(k);
        if (_write_k_mesh)
          mesh << i + 1 << ' ' << cartesian(0) << ' ' << cartesian(1) << ' ' << cartesian(2) << '\n';
        if (point.multiplicity > 0)
          samples.insert(samples.end(), {cartesian(0), cartesian(1), cartesian(2),
              k[0], k[1], k[2], point.multiplicity / total});
      }
      if (use_tetrahedra)
      {
        const double bz_volume = std::abs(reciprocal[0] * reciprocal[1].cross(reciprocal[2]));
        const double simplex_volume = bz_volume / (6.0 * total);
        tetrahedra.reserve(grid.tetrahedra.size());
        for (const auto& simplex : grid.tetrahedra)
        {
          Tetrahedron tetrahedron{{}, simplex_volume * simplex.multiplicity, simplex.multiplicity};
          for (std::size_t v = 0; v < tetrahedron.vertices.size(); ++v)
            tetrahedron.vertices[v] = cartesian_point(grid.points[simplex.vertices[v]].fractional);
          tetrahedra.push_back(tetrahedron);
        }
      }
      if (_write_k_mesh)
      {
        mesh << "$EndNodes\n$Elements\n" << grid.points.size() << '\n';
        for (std::size_t i = 1; i <= grid.points.size(); ++i)
          mesh << i << " 15 2 1 1 " << i << '\n';
        mesh << "$EndElements\n$NodeData\n1\n\"KPM integration weight\"\n1\n0\n3\n0\n1\n"
             << grid.points.size() << '\n';
        for (std::size_t i = 0; i < grid.points.size(); ++i)
          mesh << i + 1 << ' ' << grid.points[i].multiplicity / total << '\n';
        mesh << "$EndNodeData\n";
        mesh.close();
        if (!mesh)
          throw SolveFailedException("Cannot finish writing '" + filename + "'.");
      }
    }
    catch (const std::exception& error)
    {
      failure = error.what();
    }
  }

  comm.broadcast(failure);
  if (!failure.empty())
    throw SolveFailedException(failure);
  comm.broadcast(samples);
  std::vector<KPoint> points;
  points.reserve(samples.size() / 7);
  for (std::size_t i = 0; i < samples.size(); i += 7)
    points.push_back({libMesh::Point(samples[i], samples[i + 1], samples[i + 2]),
        libMesh::Point(samples[i + 3], samples[i + 4], samples[i + 5]), samples[i + 6]});
  return points;
}

std::vector<Kpm::KPoint>
Kpm::build_k_grid(std::vector<Tetrahedron>& tetrahedra, bool atom_resolved,
    const std::string& resolved_output)
{
  if (_gamma_point_calculation)
  {
    tetrahedra.clear();
    return {{libMesh::Point(), libMesh::Point(), 1.0}};
  }
  const bool use_tetrahedra = _use_tetrahedra && resolved_output != "optics" && resolved_output != "population";
  const std::string resolved_label = resolved_output == "ldos" ? "LDOS" : resolved_output;
  if (_gmp_sampling)
    return build_gmp_grid(tetrahedra, atom_resolved, resolved_output);

  std::array<unsigned int, 3> periodic_axes{};
  bool atomistic = false;
  auto options = kspace_options(ModelOptions(), periodic_axes, atomistic);
  const auto dimension = options.get_option("k_space_dimension", 0u);
  std::vector<unsigned int> divisions;
  for (unsigned int i = 0; i < dimension; ++i)
    divisions.push_back(_number_of_elements[atomistic ? periodic_axes[i] : 3 - dimension + i]);
  if (divisions.empty())
    divisions.push_back(1u);
  options.set_option("number_of_elements", divisions);
  if (atom_resolved && dimension > 0)
  {
    auto nodes = divisions;
    for (auto& n : nodes)
    {
      if (n == std::numeric_limits<unsigned int>::max())
        throw SolveFailedException("KPM LDOS reciprocal subdivisions exceed the supported range.");
      ++n;
    }
    options.set_option("number_of_nodes", nodes);
  }
  // Site-resolved and polarized responses are not scalar symmetry invariants.
  // Use the full periodic reciprocal cell, retaining the requested subdivisions.
  options.set_option("k_grid_mode", atom_resolved ? "periodic" : "wedge");
  options.set_option("k_mesh_tetrahedra", use_tetrahedra);
  options.set_option("quadrature_type", "trapezoidal");
  options.set_option("quadrature_order", "first");
  if (_write_k_mesh)
    options.set_option("write_k_mesh", get_output_directory() + (atom_resolved ? "/kpm_" + resolved_output + "_k_mesh" : "/kpm_k_mesh"));

  auto& comm = _hamiltonian->get_communicator();
  libMesh::Parallel::Communicator serial_comm;
  comm.split(comm.rank(), 0, serial_comm);
  using Callback = KspaceIntegrationTemplate<Kpm>::Callback;
  const std::unique_ptr<KspaceIntegration> integration(
      KspaceIntegration::create(this, Callback{}, options, serial_comm));

  const bool root = (comm.rank() == 0);
  const auto make_point = [&](const libMesh::Point& point, double weight)
  {
    KPoint result{point, point, weight};
    if (root)
    {
      integration->get_k_space()->inverse_transform(result.scaled);
      if (atomistic && dimension < 3)
      {
        // Kspace stores the active reciprocal coordinates in its last components.
        libMesh::Point fractional;
        for (unsigned int i = 0; i < dimension; ++i)
          fractional(periodic_axes[i]) = result.scaled(3 - dimension + i);
        result.scaled = fractional;
      }
    }
    return result;
  };

  std::map<libMesh::Point, double> local_quadrature;
  std::string failure;
  if (root)
  {
    try
    {
      integration->init();
      auto* space = integration->get_k_space();
      const auto& mesh = *space->get_k_mesh();
      if (use_tetrahedra && dimension != 3)
        throw SolveFailedException("KPM tetrahedron integration requires a 3D k-space mesh.");
      if (dimension != 0)
      {
        if (mesh.n_active_elem() == 0)
          throw SolveFailedException("TiberCAD k-space integration could not build a mesh for this cell.");
        std::ostringstream summary;
        summary << (atom_resolved ? "KPM full-cell " + resolved_label + " mesh multiplicity: " :
            "KPM irreducible k-wedge symmetry multiplicity: ") << space->get_degeneracy_factor()
                << ", active elements: " << mesh.n_active_elem();
        Messages::info(summary.str());
      }

      if (use_tetrahedra)
      {
        for (auto it = mesh.active_local_elements_begin(); it != mesh.active_local_elements_end(); ++it)
        {
          const auto& element = **it;
          if (element.type() != libMesh::TET4)
            throw SolveFailedException("KPM could not tetrahedralize the 3D k-space mesh.");
          const double volume = std::abs(element.volume());
          if (!(volume > 0.0) || !std::isfinite(volume))
            throw SolveFailedException("Invalid volume for a KPM k-space tetrahedron.");

          tetrahedra.push_back({{space->canonical_point(element.point(0)),
              space->canonical_point(element.point(1)), space->canonical_point(element.point(2)),
              space->canonical_point(element.point(3))}, volume});
        }
      }

      local_quadrature = integration->get_kpoints_and_weights();
    }
    catch (const std::exception& error)
    {
      failure = error.what();
    }
  }
  comm.broadcast(failure);
  if (!failure.empty())
    throw SolveFailedException(failure);

  const auto quadrature = integration->broadcast_kpoints(comm, local_quadrature);
  std::vector<KPoint> points;
  points.reserve(quadrature.size());
  double total_weight = 0.0;
  for (const auto& [coordinates, weight] : quadrature)
  {
    if (!std::isfinite(weight) || weight <= 0.0)
      throw SolveFailedException("Invalid quadrature weight on the KPM k-grid.");
    points.push_back(make_point(libMesh::Point(coordinates[0], coordinates[1], coordinates[2]), weight));
    total_weight += weight;
  }
  if (!std::isfinite(total_weight) || total_weight <= 0.0)
    throw SolveFailedException("KPM could not compute a positive volume for the k-grid.");

  for (auto& sample : points)
    sample.weight /= total_weight;
  return points;
}

std::vector<Kpm::KPathPoint>
Kpm::build_k_path()
{
  auto& comm = _hamiltonian->get_communicator();
  libMesh::Parallel::Communicator serial_comm;
  comm.split(comm.rank(), 0, serial_comm);
  constexpr std::size_t path_stride = 10;
  std::vector<double> coordinates;
  std::string failure;
  double cells = 0.0;
  if (comm.rank() == 0)
  {
    try
    {
      const auto& dispersion = dispersion_options();
      const auto path = dispersion.get_option("k_path", dispersion.get_option("k-path", std::string()));
      if (path.empty() || path.find('-') == std::string::npos || path.front() == '-' ||
          path.back() == '-' || path.find("--") != std::string::npos)
        throw SolveFailedException("KPM Dispersion requires a k-path such as G-X-L.");

      const auto reference = dispersion.get_option("unfold_to", std::string());
      if (!reference.empty() || dispersion.has_submodel("unfold_to"))
      {
        if (_hamiltonian->get_type() != "empirical_tb" ||
            _hamiltonian->get_atomistic_structure() == nullptr || !_hamiltonian->has_environment())
          throw SolveFailedException("KPM unfolding requires an atomistic empirical_tb Hamiltonian.");

        std::unique_ptr<Material> reference_material;
        const Material* material = nullptr;
        if (!reference.empty())
        {
          const auto& device = _hamiltonian->get_environment().get_device();
          std::set<ID> ids;
          device.extract_physical_regions(reference, ids);
          if (!ids.empty())
            material = device.get_material(*ids.begin());
          if (material == nullptr)
            throw SolveFailedException("KPM unfold_to could not find a material for region '" + reference + "'.");
        }
        else
        {
          const auto& material_options = dispersion.submodels_begin("unfold_to")->second;
          reference_material.reset(Material::create(material_options.get_name(), material_options));
          if (!reference_material)
            throw SolveFailedException("KPM could not create the unfolding reference material.");
          reference_material->init();
          material = reference_material.get();
        }

        auto options = dispersion;
        options.delete_option("unfold_to");
        if (!options.find_option("k-path"))
          options.set_option("k-path", path);
        Kspace supercell(provider_kspace_options(
            unfolding_mesh_options(options, "write_SC_mesh")), serial_comm);
        std::unique_ptr<BulkCrystal> bulk(BulkCrystal::create(material));
        if (!bulk)
          throw SolveFailedException("KPM could not create the unfolding reference crystal.");
        bulk->init();

        libMesh::RealVectorValue a, b, c;
        bulk->get_lattice_vectors(a, b, c);
        a *= 0.1;
        b *= 0.1;
        c *= 0.1;
        options.set_option("k_space_dimension", 3u);
        options.set_option("r1", a);
        options.set_option("r2", b);
        options.set_option("r3", c);

        const bool optimize_nodes = dispersion.get_option("optimize_unfolding_nodes", false);
        using libMesh::RealTensor;
        const RealTensor primitive = RealTensor(a, b, c).transpose();
        if (!std::isfinite(primitive.det()) || primitive.det() == 0.0)
          throw SolveFailedException("KPM unfolding reference has an invalid cell volume.");
        const RealTensor inverse_primitive = primitive.inverse();
        _hamiltonian->get_atomistic_structure()->get_lattice_vectors(a, b, c);
        a = inverse_primitive * (a * 0.1);
        b = inverse_primitive * (b * 0.1);
        c = inverse_primitive * (c * 0.1);
        const RealTensor cell(a, b, c);
        RealTensor integer_cell(cell);
        for (unsigned int i = 0; i < 3; ++i)
          for (unsigned int j = 0; j < 3; ++j)
            integer_cell(i, j) = std::round(cell(i, j));
        if (!std::isfinite(cell.det()) || cell.det() == 0.0 ||
            !std::isfinite(integer_cell.det()) || integer_cell.det() == 0.0)
          throw SolveFailedException("KPM could not determine the supercell transformation for unfolding.");
        RealTensor transform = integer_cell * cell.inverse();

        Kspace primitive_zone(provider_kspace_options(
            unfolding_mesh_options(options, "write_PC_mesh")), serial_comm);
        if (optimize_nodes && supercell.dimension() == 3)
        {
          // Kspace reads its basis through ModelOptions. Form the reciprocal
          // map from those same bases, so k = B_SC * M * k_PC is commensurate
          // with the provider even after strain or option-string roundoff.
          supercell.get_basis(a, b, c);
          const RealTensor reciprocal_supercell = RealTensor(a, b, c).transpose();
          primitive_zone.get_basis(a, b, c);
          const RealTensor reciprocal_primitive = RealTensor(a, b, c).transpose();
          transform = reciprocal_supercell * integer_cell * reciprocal_primitive.inverse();
        }
        const auto translations = unfolding_vectors(supercell, primitive_zone, transform.inverse());
        if (translations.empty())
          throw SolveFailedException("KPM could not determine unfolding reciprocal translations.");
        cells = static_cast<double>(translations.size());
        UnfoldingZone supercell_zone(supercell);

        struct FoldedPath
        {
          std::vector<double> coordinates;
          std::vector<libMesh::Point> supercell_points;
          std::vector<std::size_t> groups;
          std::vector<libMesh::Point> fractional_points;
        };

        const auto same_modulo_reciprocal = [&](libMesh::Point difference)
        {
          for (unsigned int axis = 3 - supercell.dimension(); axis < 3; ++axis)
            difference(axis) -= std::round(difference(axis));
          // Compare fractional coordinates, so a large supercell cannot
          // merge distinct K samples just because its reciprocal vectors shrink.
          return difference.absolute_fuzzy_equals(libMesh::Point(), unfolding_coordinate_tolerance);
        };

        struct FoldedPoint
        {
          libMesh::Point point;
          bool time_reversed = false;
        };

        // Choose one member of a time-reversal pair using supercell fractional
        // coordinates. Along a Gamma-to-boundary line this is the positive
        // segment. The spin-summed projector must reverse with the Hamiltonian.
        const auto orient_point = [&](FoldedPoint& folded)
        {
          auto fractional = folded.point;
          supercell.inverse_transform(fractional);
          const double tolerance = unfolding_coordinate_tolerance * std::max(1.0, fractional.norm());
          for (unsigned int axis = 3 - supercell.dimension(); axis < 3; ++axis)
          {
            if (std::abs(fractional(axis)) <= tolerance)
              continue;
            if (fractional(axis) < 0.0)
            {
              folded.point *= -1.0;
              folded.time_reversed = true;
            }
            return;
          }
          // Remove only arithmetic roundoff at Gamma.
          if (fractional.norm() <= tolerance)
            folded.point = libMesh::Point();
        };

        // Cache folds of identical Cartesian points across path trials.
        // Every trial still builds its own K-to-k table.
        std::map<std::array<double, 3>, FoldedPoint> trial_folds;
        const auto fold_point = [&](const libMesh::Point& point, FoldedPoint& folded)
        {
          const std::array<double, 3> key{point(0), point(1), point(2)};
          if (optimize_nodes)
          {
            const auto found = trial_folds.find(key);
            if (found != trial_folds.end())
            {
              folded = found->second;
              return true;
            }
          }
          bool found = false;
          std::array<double, 3> best_coordinates{};
          double best_norm = 0.0;
          for (const auto& g : translations)
          {
            FoldedPoint candidate{point - g};
            const double norm = candidate.point * candidate.point;
            const double tolerance = 128.0 * std::numeric_limits<double>::epsilon() *
                std::max(1.0, best_norm);
            if (found && norm > best_norm + tolerance)
              continue;
            if (!supercell_zone.contains_equivalent(candidate.point))
              continue;
            if (!optimize_nodes)
            {
              folded = candidate;
              return true;
            }

            orient_point(candidate);
            auto fractional = candidate.point;
            supercell.inverse_transform(fractional);
            const std::array<double, 3> relative{fractional(0), fractional(1), fractional(2)};
            // Equal-norm boundary images are resolved deterministically.
            // Point-group rotations are used only by the BZ membership test.
            if (!found || norm < best_norm - tolerance || relative < best_coordinates)
            {
              folded = candidate;
              best_norm = norm;
              best_coordinates = relative;
              found = true;
            }
          }
          if (found)
            trial_folds.emplace(key, folded);
          return found;
        };

        // Build in the reference crystal before applying strain. Use the same
        // representatives in the optimizer and in the Hamiltonian job list.
        const auto fold_path = [&](const ModelOptions& path_options, bool trial)
        {
          const Kspace unfolded_path(provider_kspace_options(path_options), serial_comm);
          const auto& mesh = *unfolded_path.get_k_mesh();
          FoldedPath result;
          result.coordinates.reserve(static_cast<std::size_t>(mesh.n_nodes()) * path_stride);
          auto& fractional_representatives = result.fractional_points;
          if (optimize_nodes)
            result.groups.reserve(mesh.n_nodes());
          for (unsigned int i = 0; i < mesh.n_nodes(); ++i)
          {
            auto scaled = mesh.point(i);
            const libMesh::Point point(transform * scaled);
            unfolded_path.inverse_transform(scaled);

            FoldedPoint candidate;
            if (!fold_point(point, candidate))
            {
              if (trial)
                return FoldedPath{};
              throw SolveFailedException("KPM could not fold reference k-point " + moment_point_name(point) + ".");
            }
            auto& folded = result.supercell_points;
            std::size_t index = 0;
            bool time_reversed = candidate.time_reversed;
            if (optimize_nodes)
            {
              libMesh::Point fractional = candidate.point;
              supercell.inverse_transform(fractional);
              const auto end = fractional_representatives.end();
              auto match = std::find_if(fractional_representatives.begin(), end,
                  [&](const auto& k) { return same_modulo_reciprocal(fractional - k); });
              if (match == end)
              {
                // In nonmagnetic ETB, time reversal transforms both the
                // Hamiltonian and the spin-summed primitive projector.
                match = std::find_if(fractional_representatives.begin(), end,
                    [&](const auto& k) { return same_modulo_reciprocal(fractional + k); });
                if (match != end)
                  time_reversed = !time_reversed;
              }
              index = static_cast<std::size_t>(match - fractional_representatives.begin());
              if (index == folded.size())
                fractional_representatives.push_back(fractional);
              result.groups.push_back(index);
            }
            else
            {
              const auto match = std::find_if(folded.begin(), folded.end(),
                  [&](const auto& k) { return k.absolute_fuzzy_equals(candidate.point, 1e-3); });
              index = static_cast<std::size_t>(match - folded.begin());
            }
            if (index == folded.size())
              folded.push_back(candidate.point);
            for (const auto& k : {point, folded[index], scaled})
              for (unsigned int axis = 0; axis < 3; ++axis)
                result.coordinates.push_back(k(axis));
            result.coordinates.push_back(time_reversed ? 1.0 : 0.0);
          }
          return result;
        };

        FoldedPath folded_path;
        if (optimize_nodes)
        {
          std::vector<std::string> labels;
          Utils::tokenize(options.get_option("k-path", path), labels, "-");
          if (labels.size() < 2)
            throw SolveFailedException("KPM Dispersion requires at least two symmetry points.");

          std::vector<int> nodes;
          dispersion.get_option("number_of_nodes", nodes);
          if (nodes.size() <= 1 && dispersion.find_option("number_of_nodes_per_segment"))
            nodes.assign(labels.size() - 1, dispersion.get_option("number_of_nodes_per_segment", 2));
          else if (nodes.empty())
            nodes.push_back(20);
          if ((nodes.size() != 1 && nodes.size() != labels.size() - 1) ||
              std::any_of(nodes.begin(), nodes.end(), [](int n) { return n < 2; }))
            throw SolveFailedException("KPM Dispersion requires at least two nodes per segment.");

          // A path option can request a mesh file. Only the chosen path
          // should write it, never a trial mesh.
          auto trial_options = options;
          trial_options.delete_option("write_k_mesh");
          trial_options.delete_option("number_of_nodes_per_segment");
          const auto requested = nodes;
          std::size_t requested_k = 0, requested_K = 0, trials = 0, foldable_trials = 0;
          bool changed = false;
          std::vector<std::string> coverage_logs;
          {
            QuietOutput quiet;
            // Use the reference path geometry for the scalar-to-segment
            // conversion and the strained supercell basis for folding.
            auto endpoints = trial_options;
            endpoints.set_option("number_of_nodes", std::vector<int>(labels.size() - 1, 2));
            const Kspace reference_path(provider_kspace_options(endpoints), serial_comm);
            std::vector<double> lengths;
            std::vector<libMesh::Point> ideal_displacements, vertices;
            for (const auto& label : labels)
            {
              auto point = reference_path.get_symmetry_point(label);
              reference_path.transform_point(point);
              vertices.emplace_back(transform * point);
            }
            double path_length = 0.0;
            for (std::size_t i = 0; i + 1 < labels.size(); ++i)
            {
              libMesh::Point displacement = reference_path.get_symmetry_point(labels[i + 1]) -
                  reference_path.get_symmetry_point(labels[i]);
              // The rows of integer_cell express the direct supercell vectors
              // in the primitive basis. Its product with a primitive reciprocal
              // displacement gives ideal supercell fractional coordinates,
              // without a round trip through string-formatted Cartesian bases.
              ideal_displacements.emplace_back(integer_cell * displacement);
              reference_path.transform_point(displacement);
              const auto length = displacement.norm();
              if (!(length > 0.0) || !std::isfinite(length))
                throw SolveFailedException("KPM Dispersion requires distinct consecutive symmetry points.");
              path_length += length;
              lengths.push_back(length);
            }
            if (!std::isfinite(path_length))
              throw SolveFailedException("KPM Dispersion requires a finite k-path length.");

            if (nodes.size() == 1 && lengths.size() > 1)
            {
              const auto total_intervals = nodes.front() - 1;
              nodes.clear();
              for (const auto length : lengths)
                nodes.push_back(1 + std::max(1, static_cast<int>(std::round(total_intervals * (length / path_length)))));
            }
            trial_options.set_option("number_of_nodes", nodes);
            folded_path = fold_path(trial_options, false);
            requested_k = folded_path.groups.size();
            requested_K = folded_path.supercell_points.size();

            std::size_t first = 0;
            for (std::size_t i = 0; i < nodes.size(); ++i)
            {
              const int target = nodes[i];
              const auto coverage = unfolding_segment_coverage(supercell, vertices[i], vertices[i + 1], translations);
              const auto candidates = unfolding_node_candidates(ideal_displacements[i], target, coverage.intervals);
              const auto missing_endpoints = [&](const FoldedPath& trial, int count)
              {
                std::size_t missing = 0;
                for (const auto& endpoint : coverage.endpoints)
                {
                  bool sampled = false;
                  for (std::size_t j = first; j < first + count; ++j)
                  {
                    const auto& point = trial.fractional_points[trial.groups[j]];
                    if (same_modulo_reciprocal(endpoint - point) || same_modulo_reciprocal(endpoint + point))
                    {
                      sampled = true;
                      break;
                    }
                  }
                  missing += !sampled;
                }
                return missing;
              };
              const auto original_missing = missing_endpoints(folded_path, target);
              const auto reuses_on_segment = [&](const FoldedPath& trial, int count)
              {
                const auto begin = trial.groups.begin() + first;
                const std::set<std::size_t> unique(begin, begin + count);
                return unique.size() < static_cast<std::size_t>(count);
              };
              auto candidate_nodes = nodes;
              // Endpoint-complete meshes take priority over a lower K count.
              // A finer nested mesh can require more distinct K points.
              for (const auto& [fallback, distance, candidate] : candidates)
              {
                if (candidate == target)
                {
                  if (original_missing == 0)
                    break;
                  continue;
                }

                candidate_nodes[i] = candidate;
                trial_options.set_option("number_of_nodes", candidate_nodes);
                ++trials;
                auto trial = fold_path(trial_options, true);
                const auto trial_K = trial.supercell_points.size();
                if (trial_K == 0)
                  continue;
                ++foldable_trials;
                if (missing_endpoints(trial, candidate) > 0)
                  continue;

                if (fallback && original_missing == 0)
                {
                  const auto original_K = folded_path.supercell_points.size();
                  // A mesh outside the nested family must improve the actual
                  // cost and the number of reference samples per Hamiltonian.
                  if (trial_K >= original_K ||
                      static_cast<long double>(trial_K) * folded_path.groups.size() >=
                      static_cast<long double>(original_K) * trial.groups.size())
                    continue;
                }
                else if (original_missing == 0 && !reuses_on_segment(trial, candidate))
                  continue;

                nodes[i] = candidate;
                folded_path = std::move(trial);
                changed = true;
                break;
              }
              if (missing_endpoints(folded_path, nodes[i]) > 0)
                throw SolveFailedException("KPM could not select a uniform mesh covering all folded endpoints on " +
                    labels[i] + "-" + labels[i + 1] + ".");
              coverage_logs.push_back("KPM unfolding coverage " + labels[i] + "-" + labels[i + 1] +
                  ": " + std::to_string(target) + " -> " + std::to_string(nodes[i]) + " nodes; folded endpoints " +
                  std::to_string(coverage.endpoints.size() - original_missing) + "/" +
                  std::to_string(coverage.endpoints.size()) + " -> " + std::to_string(coverage.endpoints.size()) +
                  "/" + std::to_string(coverage.endpoints.size()) +
                  ". Full endpoint coverage takes priority over K count and K/k.");
              first += nodes[i] - 1;
            }
          }
          const auto format_nodes = [](const std::vector<int>& counts)
          {
            std::ostringstream text;
            if (counts.size() > 1)
              text << '(';
            for (std::size_t i = 0; i < counts.size(); ++i)
            {
              if (i > 0)
                text << ", ";
              text << counts[i];
            }
            if (counts.size() > 1)
              text << ')';
            return text.str();
          };
          Messages::info("KPM optimize_unfolding_nodes: number_of_nodes " + format_nodes(requested) +
              " -> " + format_nodes(nodes) + "; reference k-points " + std::to_string(requested_k) +
              " -> " + std::to_string(folded_path.groups.size()) +
              "; supercell K-points (time reversal) " + std::to_string(requested_K) +
              " -> " + std::to_string(folded_path.supercell_points.size()) + "; " +
              std::to_string(foldable_trials) + "/" + std::to_string(trials) + " alternative paths folded." +
              (changed ? "" : " Kept the requested mesh."));
          for (const auto& message : coverage_logs)
            Messages::info(message);
          if (options.find_option("write_k_mesh"))
          {
            options.delete_option("number_of_nodes_per_segment");
            options.set_option("number_of_nodes", nodes);
            const Kspace selected_path(provider_kspace_options(options), serial_comm);
          }
        }
        else
          folded_path = fold_path(options, false);

        coordinates = std::move(folded_path.coordinates);
        const auto& folded_points = folded_path.supercell_points;
        if (options.find_option("write_k_points"))
        {
          const auto filename = options.get_option("write_k_points", std::string());
          std::ofstream out(filename);
          out << std::setprecision(16);
          for (const auto& k : folded_points)
            out << k(1) << ' ' << k(2) << '\n';
          if (!out)
            throw SolveFailedException("Could not write folded KPM k-points to '" + filename + "'.");
        }

        Messages::info("KPM unfolding: " + std::to_string(translations.size()) + " reciprocal translations, " +
            std::to_string(coordinates.size() / path_stride) + " reference k-points folded into " +
            std::to_string(folded_points.size()) + " supercell K-points.");
        if (optimize_nodes && folded_points.size() < 40)
        {
          std::vector<std::size_t> counts(folded_points.size(), 0);
          for (const auto group : folded_path.groups)
            ++counts[group];
          std::ostringstream table;
          table << "KPM unfolding representatives in supercell reciprocal coordinates" << std::setprecision(12);
          for (std::size_t i = 0; i < folded_points.size(); ++i)
          {
            auto fractional = folded_points[i];
            supercell.inverse_transform(fractional);
            table << "\n  (" << fractional(0) << ", " << fractional(1) << ", " << fractional(2)
                  << ") for " << counts[i] << " reference k-point(s)";
          }
          kpm::progress(table.str());
        }
      }
      else
      {
        std::array<unsigned int, 3> periodic_axes{};
        bool atomistic = false;
        auto options = kspace_options(dispersion, periodic_axes, atomistic);
        if (options.get_option("k_space_dimension", 0u) == 0)
          throw SolveFailedException("KPM spectral_function requires a periodic direction.");

        // Use TiberCAD's reciprocal lattice and symmetry points. Sample the
        // segments locally so even a short segment retains both its endpoints.
        options.delete_option("k-path");
        options.delete_option("k_path");
        options.delete_option("k_spacing");
        options.set_option("k_grid_mode", "legacy");
        options.set_option("number_of_nodes", 2);
        const Kspace space(options, serial_comm);
        const auto record_point = [&](const libMesh::Point& point)
        {
          auto scaled = point;
          space.inverse_transform(scaled);
          for (const auto& k : {point, point, scaled})
            for (unsigned int axis = 0; axis < 3; ++axis)
            {
              if (!std::isfinite(k(axis)))
                throw SolveFailedException("KPM Dispersion contains a non-finite k-point.");
              coordinates.push_back(k(axis));
            }
          coordinates.push_back(0.0);
        };

        std::vector<std::string> labels;
        Utils::tokenize(path, labels, "-");
        if (labels.size() < 2)
          throw SolveFailedException("KPM Dispersion requires at least two symmetry points.");

        std::vector<libMesh::Point> vertices;
        std::vector<double> lengths;
        double path_length = 0.0;
        for (const auto& label : labels)
        {
          auto point = space.get_symmetry_point(label);
          space.transform_point(point);
          if (!vertices.empty())
          {
            const double length = (point - vertices.back()).norm();
            if (!(length > 0.0) || !std::isfinite(length))
              throw SolveFailedException("KPM Dispersion requires distinct consecutive symmetry points.");
            lengths.push_back(length);
            path_length += length;
          }
          vertices.push_back(point);
        }
        if (!std::isfinite(path_length))
          throw SolveFailedException("KPM Dispersion requires a finite k-path length.");

        std::vector<int> nodes;
        dispersion.get_option("number_of_nodes", nodes);
        if (nodes.size() <= 1 && dispersion.find_option("number_of_nodes_per_segment"))
          nodes.assign(lengths.size(), dispersion.get_option("number_of_nodes_per_segment", 2));
        else if (nodes.empty())
          nodes.push_back(20);

        if (std::any_of(nodes.begin(), nodes.end(), [](int n) { return n < 2; }) ||
            (nodes.size() != 1 && nodes.size() != lengths.size()))
          throw SolveFailedException("KPM Dispersion requires at least two nodes per segment.");

        record_point(vertices.front());
        for (std::size_t i = 0; i < lengths.size(); ++i)
        {
          const int subdivisions = nodes.size() == lengths.size() ? nodes[i] - 1 :
              std::max(1, static_cast<int>(std::round((nodes.front() - 1) * (lengths[i] / path_length))));
          const auto segment = vertices[i + 1] - vertices[i];
          for (int j = 1; j < subdivisions; ++j)
            record_point(vertices[i] + segment * (static_cast<double>(j) / subdivisions));
          record_point(vertices[i + 1]);
        }
      }
    }
    catch (const std::exception& error)
    {
      failure = error.what();
    }
  }
  comm.broadcast(failure);
  if (!failure.empty())
    throw SolveFailedException(failure);
  comm.broadcast(coordinates);
  comm.broadcast(cells);

  std::vector<KPathPoint> path;
  path.reserve(coordinates.size() / path_stride);
  for (std::size_t i = 0; i < coordinates.size(); i += path_stride)
  {
    const libMesh::Point point(coordinates[i], coordinates[i + 1], coordinates[i + 2]);
    const double distance = path.empty() ? 0.0 :
        path.back().distance + (point - path.back().cartesian).norm();
    if (!std::isfinite(distance) || (!path.empty() && distance <= path.back().distance))
      throw SolveFailedException("KPM Dispersion requires distinct consecutive k-points.");
    const libMesh::Point folded(coordinates[i + 3], coordinates[i + 4], coordinates[i + 5]);
    const libMesh::Point scaled(coordinates[i + 6], coordinates[i + 7], coordinates[i + 8]);
    path.push_back({point, scaled, folded, distance, cells, coordinates[i + 9] != 0.0});
  }
  return path;
}

int
Kpm::assemble_csr(const libMesh::Point& point, std::vector<int>& rows,
    std::vector<int>& columns, std::vector<libMesh::Complex>& values, const ModelOptions* options)
{
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = comm.rank() == 0;
  bool prefetched = options == nullptr && _prefetched.ready;
  for (unsigned int axis=0;axis<3;++axis) prefetched = prefetched && point(axis) == _prefetched.point(axis);
  if (prefetched)
  {
    const int dimension = _prefetched.dimension;
    rows = std::move(_prefetched.rows);columns = std::move(_prefetched.columns);values = std::move(_prefetched.values);
    _prefetched.ready = false;
    return dimension;
  }
  _prefetched = PrefetchedCsr();
  kpm::PhaseTimer assembly(kpm::Assembly, root);
  int dimension;
  {
    // Hide only these repetitive provider info messages during KPM assembly.
    // The RAII scope restores logging even if reinit/assembly/export throws.
    Messages::ScopedInfoFilter provider_log([](const std::string& message)
    {
      return message == "Assign Virtual Species" || message == "Printing upg file";
    });
    QuietOutput quiet;
    if (options == nullptr)
    {
      bool resident = _provider_sweep_ready && _provider_has_h;
      for (unsigned int axis = 0; axis < 3; ++axis)
        resident = resident && point(axis) == _provider_point(axis);
      if (!resident)
      {
        const bool reused = _hamiltonian->assemble_k_point(point, _provider_sweep_ready);
        _provider_sweep_ready = true;
        _provider_has_h = true;
        _provider_point = point;
        if (root) kpm_profile_count(reused ? kpm::ProviderKUpdates : kpm::ProviderReinits, 1);
      }
      else if (root) kpm_profile_count(kpm::ProviderHReuses, 1);
    }
    else
    {
      // Optical operator assembly may replace the provider's resident H.
      _provider_has_h = false;
      _hamiltonian->assemble(*options);
    }

    // Some providers only set their overlap flag during assembly.
    int has_overlap = _hamiltonian->is_generalized();
    comm.max(has_overlap);
    if (has_overlap)
      throw SolveFailedException("KPM requires a Hamiltonian in an orthogonal basis (S = I).");

    dimension = _hamiltonian->get_H_dim();
    const int capacity = _hamiltonian->get_H_nnz();
    int invalid_dimensions = (dimension < 0 || dimension == std::numeric_limits<int>::max() ||
        capacity < 0 || (root && dimension == 0));
    comm.max(invalid_dimensions);
    if (invalid_dimensions)
      throw SolveFailedException("Invalid dimensions from the KPM Hamiltonian provider.");

    // The FEM exporter grows its buffers by 25 percent when necessary.
    values.resize(std::max(4, capacity));
    columns.resize(values.size());
    rows.assign(static_cast<std::size_t>(dimension) + 1, -1);
    // Some providers finalize their CSR collectively.
    _hamiltonian->get_H_csr(values, columns, rows);
  }
  return dimension;
}

namespace
{
  std::string partial_path(const std::string& base,const kpm::MomentKey& key)
  {
    kpm::Fingerprint hash;
    hash.add(key);
    return base+".partial/"+std::to_string(hash.value())+".bin";
  }
}

std::vector<double> Kpm::adaptive_payload(const SpectrumMoments& x,int streak,
    const std::vector<double>& statistics) const
{
  std::vector<double> data;
  data.reserve(x.moments.size()+8+statistics.size());
  data.insert(data.end(),x.moments.begin(),x.moments.end());
  data.insert(data.end(),{double(x.probes),0.,double(streak),_probe_abs,_probe_rel,
      double(_min_vectors),_density_grid.custom?_density_grid.lower:x.center-x.half_width,
      _density_grid.custom?_density_grid.upper:x.center+x.half_width});
  data.insert(data.end(),statistics.begin(),statistics.end());
  return data;
}

// All backends deliver separate moment columns for one k at a time.
// The callback owns the prepared operator until this task converges.
template<class Expand>
void Kpm::adaptive_trace(SpectrumMoments& sample, std::int64_t seed, int step, Expand expand) const
{
  kpm::ProbeStats stats;
  std::vector<double> edges, idos, unused, bins, columns;
  std::vector<std::int64_t> seeds;
  const int initial=sample.probes;
  bool timed=!_partial_output.empty();
  auto last=std::chrono::steady_clock::now();
  if (initial)
  {
    stats.restore(initial,sample.streak,std::move(sample.statistics));
    edges=energy_grid(MomentCache{{libMesh::Point(), &sample}});
    idos.resize(edges.size());
    unused.resize(edges.size());
    bins.resize(edges.size()-1);
  }
  else sample.moments.assign(_num_moments,0.0);
  sample.converged = false;
  while (sample.probes < _max_vectors)
  {
    const int done = sample.probes;
    const int count = std::min({64, _max_vectors-done, done<_min_vectors ? _min_vectors-done : step});
    seeds.resize(count);
    columns.resize(std::size_t(count)*_num_moments);
    for (int j=0; j<count; ++j)
    {
      kpm::Fingerprint hash;
      hash.add(seed);
      hash.add(done+j);
      seeds[j] = std::int64_t(1+(hash.value() & UINT64_C(0x3fffffffffffffff)));
    }
    double center=0, width=0;
    // RNG indices are global to this k. Operator reuse starts only after
    // a batch in the current process, including when resuming from disk.
    expand(done-initial, count, seeds, columns, center, width);
    if (!done)
    {
      sample.center=center;
      sample.half_width=width;
      edges=energy_grid(MomentCache{{libMesh::Point(), &sample}});
      idos.resize(edges.size());
      unused.resize(edges.size());
      bins.resize(edges.size()-1);
    }
    else if (sample.center!=center || sample.half_width!=width)
      throw std::runtime_error("Adaptive DOS scale changed. Use Gershgorin bounds.");
    for (int j=0; j<count; ++j)
    {
      const auto* x=columns.data()+std::size_t(j)*_num_moments;
      const int status=kpm_reconstruct_jackson(_num_moments,x,center,width,int(edges.size()),
          edges.data(),unused.data(),idos.data(),2);
      if (status) throw std::runtime_error(kpm_error(status));
      for (std::size_t i=0; i<bins.size(); ++i)
        bins[i]=(idos[i+1]-idos[i])/(edges[i+1]-edges[i]);
      stats.add(bins);
      ++sample.probes;
      for (int m=0; m<_num_moments; ++m)
        sample.moments[m]+=(x[m]-sample.moments[m])/sample.probes;
    }
    if (sample.probes>=_min_vectors && stats.check(_probe_abs,_probe_rel))
    {
      sample.converged=true;
      break;
    }
    if (timed && sample.probes<_max_vectors &&
        std::chrono::duration<double>(std::chrono::steady_clock::now()-last).count()>=_checkpoint_interval)
    {
      try
      {
        auto cfg=_partial_config;
        auto rec=sample.checkpoint_record;
        cfg.dimension=rec.dimension;
        rec.center=sample.center;
        rec.half_width=sample.half_width;
        const auto path=partial_path(_partial_output,sample.checkpoint_key);
        // First append syncs and atomically installs a single-record journal.
        kpm::MomentFileWriter out(path,cfg,nullptr,false);
        out.append(sample.checkpoint_key,rec,adaptive_payload(sample,stats.streak(),stats.pack()));
        sample.wrote_partial=true;
        last=std::chrono::steady_clock::now();
      }
      catch (const std::exception& e)
      {
        timed=false;
        std::fprintf(stderr,"KPM warning: intermediate checkpoint disabled for this k point (%s)\n",e.what());
      }
    }
  }
  sample.streak=stats.streak();
  if (_save_cache!=CacheSaveMode::none) sample.statistics=stats.pack();
}

void Kpm::adaptive_csr(SpectrumMoments& sample, std::int64_t seed, int n, int nnz,
    int* rows, int* cols, libMesh::Complex* values, int block, int devices) const
{
  struct Release { ~Release(){ kpm_release_operator(); } } release;
  int dummy=0;
  libMesh::Complex unused{};
  adaptive_trace(sample,seed,_use_gpu?4:1,[&](int done,int count,auto& seeds,auto& out,double& center,double& width)
  {
    std::array<char,256> error{};
    const int status=kpm_compute_moments(n,nnz,rows,nnz?cols:&dummy,nnz?values:&unused,
        _num_moments,1,count,seeds.data(),_seed,&center,&width,out.data(),_use_gpu,
        int(_cpu_parallel),error.data(),error.size(),0,&dummy,&unused,n,double(n),
        _lanczos_steps,1,&dummy,block,done?2:1,devices,0,0);
    if (status) throw std::runtime_error(error.front()?error.data():kpm_error(status));
  });
}

std::string
Kpm::compute_moments(const libMesh::Point& folded, const std::vector<MomentRequest>& requests,
    double& moment_seconds, std::size_t processed, std::size_t total, const kpm::MomentFileRecord* validate,
    const std::function<void()>& while_gpu, kpm::KQueue* k_queue, std::size_t task_id, kpm::CpuKQueue* cpu_queue, kpm::MpiTasks* mpi_tasks)
{
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = (comm.rank() == 0);
  std::vector<libMesh::Complex> values;
  std::vector<int> columns, rows;
  const int dimension = assemble_csr(folded, rows, columns, values);

  std::string rejection, failure;
  const bool distributed = !mpi_tasks && comm.size() > 1 && _moment_ranks.size() > 1;
  kpm::MpiMomentState mpi_state;
  libMesh::Parallel::Communicator moment_comm;
  const auto* numeric_comm=&comm;
  const bool selected=std::find(_moment_ranks.begin(),_moment_ranks.end(),static_cast<int>(comm.rank()))!=_moment_ranks.end();
  std::vector<int> numeric_ranks=_moment_ranks;
  if(distributed && _moment_ranks.size()!=comm.size())
  {
    // Exclude duplicate GPU ranks from replicated-H buffers and collectives.
    // They still enter provider assembly and the lightweight action protocol.
    comm.split(selected?0:1,comm.rank(),moment_comm);
    numeric_comm=&moment_comm;
    std::iota(numeric_ranks.begin(),numeric_ranks.end(),0);
  }
  bool pipeline_announced = false;
  int pipeline_started = 0;
  const auto root_compute = [&]
  {
    try
    {
      const auto compute = [&]() -> std::string
      {
        kpm::PhaseTimer preparation(kpm::Prepare);
        const int nonzeros = prepare_csr(dimension, rows, columns, values);
        kpm::MomentFileRecord record;
        record.dimension = dimension;
        for (int axis = 0; axis < 3; ++axis)
          record.folded_k[axis] = folded(axis);
        if (validate != nullptr && validate->dimension > 0 && validate->dimension != dimension)
          return "Hamiltonian dimension changed from " + std::to_string(validate->dimension) +
              " to " + std::to_string(dimension);
        if (_save_cache != CacheSaveMode::none || validate != nullptr || (requests.front().adaptive && requests.front().sample.probes))
        {
          kpm::Fingerprint hash;
          hash.add(dimension);
          hash.add(nonzeros);
          hash.append(rows.data(), rows.size() * sizeof(rows.front()));
          hash.append(columns.data(), static_cast<std::size_t>(nonzeros) * sizeof(columns.front()));
          // Roundoff in phases at the same Cartesian k can change the last bits of CSR values.
          double largest = 0.0;
          for (int i = 0; i < nonzeros; ++i)
            largest = std::max(largest, std::abs(values[i]));
          const double quantum = (largest > 1.0 ? std::ldexp(1.0, std::ilogb(largest)) : 1.0) * 1e-10;
          for (int i = 0; i < nonzeros; ++i)
          {
            hash.add(std::llround(values[i].real() / quantum));
            hash.add(std::llround(values[i].imag() / quantum));
          }
          // Include the exponent, since the quantization scale tracks the matrix.
          hash.add(quantum);
          record.hamiltonian = hash.value();
          if (validate != nullptr)
          {
            if (record.hamiltonian != validate->hamiltonian)
              return "Hamiltonian matrix changed at " + moment_point_name(folded);
            requests.front().record = record;
            return {};
          }
        }
        int color_period = 1;
        int num_probes = requests.front().adaptive ? 1 : _num_probes;
        std::vector<int> color;
        if (_colored_probes && requests.front().cells == 0.0)
        {
          const int color_count = color_orbitals(rows, columns, values, color);
          std::int64_t period = 1;
          while (period < color_count)
            period *= 2;
          const auto count = (1 + (_num_probes - 1) / period) * period;
          if (count > std::numeric_limits<int>::max())
            throw SolveFailedException("KPM colored probe count exceeds the supported range.");
          color_period = static_cast<int>(period);
          num_probes = static_cast<int>(count);
        }

        record.probe_count=num_probes;
        if (requests.front().adaptive)
        {
          const auto& req=requests.front();
          auto& x=req.sample;
          if (x.probes && x.cached_hash!=record.hamiltonian)
          {
            if (!x.partial) throw SolveFailedException("Cannot resume adaptive DOS after Hamiltonian change.");
            Messages::warning("Ignoring stale intermediate DOS checkpoint at "+moment_point_name(folded));
            x=SpectrumMoments{};
          }
          x.checkpoint_key=moment_key(req.point,folded,req.cells,req.time_reversed);
          x.checkpoint_record=record;
        }
        int block_size = 1;
        if (_use_bsr && _hamiltonian->get_type() == "empirical_tb")
        {
          const auto* structure = _hamiltonian->get_atomistic_structure();
          const auto atoms = structure ? structure->get_N_atoms() : 0u;
          if (atoms > 0 && dimension % atoms == 0)
            block_size = dimension / atoms;
        }
        if (requests.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / num_probes))
          throw SolveFailedException("KPM probe count at one supercell K exceeds the supported range.");
        const int projections = static_cast<int>(requests.size());
        const auto cells = requests.front().cells;
        if (total > 0)
        {
          if (cells > 0.0)
            kpm::progress("Processing supercell K " + moment_point_name(folded) +
                " for " + std::to_string(projections) + " reference k-point(s) (" +
                std::to_string(processed + 1) + "-" + std::to_string(processed + requests.size()) +
                "/" + std::to_string(total) + ").");
          else
            kpm::progress(k_point_header(requests.front().scaled, processed + 1, total));
        }

        const auto start = KpmClock::now();
        int groups = 0;
        int orbitals_per_atom = dimension;
        auto& group = _unfold_group;
        std::vector<libMesh::Complex> phase;
        double norm_squared = dimension;
        if (cells > 0.0)
        {
          const auto* structure = _hamiltonian->get_atomistic_structure();
          const auto& atoms = structure->get_structure_atoms();
          if (atoms.empty() || atoms.size() != structure->get_N_without_H() ||
              static_cast<std::size_t>(dimension) < atoms.size() || dimension % atoms.size() != 0)
            throw SolveFailedException("KPM unfolding requires a uniform ETB orbital basis without passivation.");

          // Labels and actual relaxed positions are fixed during one solve.
          // Preserve ETB's orbital order; only schedule projectors in batches.
          if (_unfold_positions.empty())
          {
            _unfold_dimension=dimension;
            _unfold_orbitals=dimension/atoms.size();
            std::map<Atom::label_t,int> sublattices;
            group.clear();group.reserve(dimension);
            _unfold_positions.reserve(atoms.size());
            for (const auto& atom:atoms)
            {
              const auto [it,inserted]=sublattices.try_emplace(atom.get_label(),_unfold_groups);
              if(inserted)_unfold_groups+=_unfold_orbitals;
              for(int orbital=0;orbital<_unfold_orbitals;++orbital)group.push_back(it->second+orbital+1);
              _unfold_positions.emplace_back(atom.get_position());
            }
          }
          if (_unfold_dimension!=dimension || _unfold_positions.size()!=atoms.size())
            throw SolveFailedException("KPM unfolding basis changed during the k sweep.");
          orbitals_per_atom=_unfold_orbitals;
          groups=_unfold_groups;

          // ETB divides each weight by the number of unfolding translations.
          // A sublattice with fewer atoms contributes only its occupied sites.
          norm_squared = static_cast<double>(dimension) / cells;
        }

        // Bound both phase and transient moment tables independently of the
        // number of reference k points folded onto this K.
        const std::size_t phase_bytes=groups?sizeof(libMesh::Complex)*_unfold_positions.size():1;
        const auto batch_limit=std::min<std::size_t>({64,
            std::max<std::size_t>(1,(32u*1024u*1024u)/phase_bytes),
            std::max<std::size_t>(1,(16u*1024u*1024u)/sizeof(double)/_num_moments)});
        std::vector<std::int64_t> seeds;
        const std::int64_t bounds_seed=(groups || requests.front().adaptive)?_seed:requests.front().seed;
        std::vector<double> moments;
        double center=0.0, half_width=0.0;
        libMesh::Complex unused_value{};
        int unused_column = 1;
        const int no_group = 0;
        std::array<char, 256> error{};
        preparation.stop();

        if(mpi_tasks) {
          kpm::MpiPacket task;
          task.integers={dimension,_num_moments,num_probes,projections,groups,orbitals_per_atom,
              int(_use_gpu),int(_cpu_parallel),_lanczos_steps,color_period,block_size,int(batch_limit),nonzeros};
          task.integers.insert(task.integers.end(),rows.begin(),rows.end());
          task.integers.insert(task.integers.end(),columns.begin(),columns.begin()+nonzeros);
          if(groups)task.integers.insert(task.integers.end(),group.begin(),group.end());
          if(color_period>1)task.integers.insert(task.integers.end(),color.begin(),color.end());
          task.seeds.push_back(bounds_seed);
          task.reals={norm_squared,cells};
          if(groups)for(const auto& position:_unfold_positions)
            for(int axis=0;axis<3;++axis)task.reals.push_back(position(axis));
          for(const auto& request:requests) {
            task.integers.push_back(request.time_reversed?1:0);
            task.seeds.push_back(request.seed);
            for(int axis=0;axis<3;++axis)task.reals.push_back(request.point(axis));
          }
          if (requests.front().adaptive)
          {
            const auto& x=requests.front().sample;
            if (x.probes)
            {
              task.reals={double(x.probes),double(x.streak),x.center,x.half_width};
              task.reals.insert(task.reals.end(),x.moments.begin(),x.moments.end());
              task.reals.insert(task.reals.end(),x.statistics.begin(),x.statistics.end());
            }
            else task.reals.clear();
            if (!_partial_output.empty())
            {
              task.seeds.insert(task.seeds.end(),x.checkpoint_key.begin(),x.checkpoint_key.end());
              task.seeds.push_back(static_cast<std::int64_t>(record.hamiltonian));
              task.reals.insert(task.reals.end(),record.folded_k.begin(),record.folded_k.end());
            }
          }
          task.values.assign(values.begin(),values.begin()+nonzeros);
          mpi_tasks->submit(std::move(task),[saved=requests,record,M=_num_moments](kpm::MpiPacket&& result) {
            if(result.reals.size()<2+std::size_t(M)*saved.size() || (!saved.front().adaptive && result.reals.size()!=2+std::size_t(M)*saved.size()))
              throw std::runtime_error("Invalid scalar MPI result size");
            for(std::size_t p=0;p<saved.size();++p) {
              auto& sample=saved[p].sample;
              sample.center=result.reals[0];sample.half_width=result.reals[1];
              if (saved[p].adaptive)
              {
                sample.probes=result.integers.at(0);
                sample.converged=result.integers.at(1)!=0;
                sample.streak=result.integers.at(2);
                sample.wrote_partial=sample.wrote_partial || result.integers.at(3)!=0;
                sample.statistics.assign(result.reals.begin()+2+M,result.reals.end());
              }
              sample.moments.assign(result.reals.begin()+2+p*M,result.reals.begin()+2+(p+1)*M);
              saved[p].record=record;saved[p].record.center=sample.center;
              saved[p].record.half_width=sample.half_width;
            }
            if(saved.front().completed)saved.front().completed->store(true,std::memory_order_release);
          });
          return {};
        }

        if(k_queue && dimension<16384)
          k_queue->serial_barrier(static_cast<double>(_num_probes)*projections);
        if(k_queue && dimension>=16384 && _num_moments>=512)
        {
          // Include transient raw/export copies and the bounded phase/moment
          // tables in admission. A single oversized H is allowed, but alone.
          const std::size_t task_bytes=(static_cast<std::size_t>(dimension)+1)*16+
              static_cast<std::size_t>(dimension)*24+static_cast<std::size_t>(nonzeros)*48+
              batch_limit*(phase_bytes+static_cast<std::size_t>(_num_moments)*sizeof(double));
          k_queue->reserve(task_bytes);
          void* handle=nullptr;
          const int prepared=kpm_k_prepare(dimension,nonzeros,rows.data(),
              nonzeros?columns.data():&unused_column,nonzeros?static_cast<void*>(values.data()):&unused_value,
              bounds_seed,_lanczos_steps,&handle,error.data(),error.size());
          if(prepared)throw SolveFailedException(error.front()?error.data():kpm_error(prepared));
          std::shared_ptr<void> snapshot(handle,kpm_k_destroy);
          k_queue->initialize(handle,dimension,nonzeros,_num_moments);
          auto saved_requests=requests;
          auto saved_group=groups?group:std::vector<int>{};
          auto saved_color=std::move(color);
          const double work=k_queue->weight(dimension,nonzeros,_num_moments,num_probes*projections);
          k_queue->submit(task_id,task_bytes,work,static_cast<double>(_num_probes)*projections,
              [this,snapshot,saved_requests,record,saved_group=std::move(saved_group),
               saved_color=std::move(saved_color),dimension,nonzeros,num_probes,groups,orbitals_per_atom,
               norm_squared,color_period,block_size,batch_limit,cells](bool bounded) -> kpm::KTaskTimes
          {
            kpm::KTaskTimes totals;
            if (saved_requests.front().adaptive)
            {
              const auto& request=saved_requests.front();
              adaptive_trace(request.sample,request.seed,4,[&](int done,int count,auto& seeds,auto& out,double& center,double& width)
              {
                int dummy=0;
                libMesh::Complex unused{};
                double timing[5]{};
                std::array<char,256> error{};
                kpm_profile_scalar(dimension,nonzeros,count,_num_moments);
                const int status=kpm_k_compute(snapshot.get(),_num_moments,1,count,seeds.data(),
                    out.data(),0,&dummy,&unused,dimension,norm_squared,1,&dummy,block_size,
                    done!=0,bounded,&center,&width,timing,error.data(),error.size());
                totals.recurrence+=timing[0]; totals.reduction+=timing[1]; totals.selection+=timing[2];
                totals.upload+=timing[3]; totals.download+=timing[4];
                if (status) throw std::runtime_error(error.front()?error.data():kpm_error(status));
              });
              request.record=record;
              request.record.center=request.sample.center;
              request.record.half_width=request.sample.half_width;
              if (request.completed) request.completed->store(true,std::memory_order_release);
              return totals;
            }
            std::vector<std::int64_t> batch_seeds;
            std::vector<double> batch_moments;
            std::vector<libMesh::Complex> batch_phase;
            std::array<char,256> error{};int dummy=0;libMesh::Complex unused{};
            for(int attempt=0;attempt<2;++attempt)
            {
              int status=0;
              for(std::size_t first=0;first<saved_requests.size();first+=batch_limit)
              {
                const int count=std::min(batch_limit,saved_requests.size()-first);
                batch_seeds.resize(count);batch_moments.resize(static_cast<std::size_t>(_num_moments)*count);
                batch_phase.resize(groups?_unfold_positions.size()*count:0);
                for(int p=0;p<count;++p)batch_seeds[p]=saved_requests[first+p].seed;
                if(groups)
                {
                  const auto atoms=_unfold_positions.size();const double amplitude=1/std::sqrt(cells);
                  const auto make_phase=[&](std::size_t index,int)
                  {
                    const auto& request=saved_requests[first+index/atoms];
                    const double sign=request.time_reversed?-0.1:0.1;
                    batch_phase[index]=std::polar(amplitude,sign*(request.point*_unfold_positions[index%atoms]));
                  };
                  if(batch_phase.size()>=32768)parallel_jobs(batch_phase.size(),worker_count(batch_phase.size()),make_phase);
                  else for(std::size_t i=0;i<batch_phase.size();++i)make_phase(i,0);
                }
                double center=0,width=0,timing[5]{};
                kpm_profile_scalar(dimension,nonzeros,num_probes*count,_num_moments);
                status=kpm_k_compute(snapshot.get(),_num_moments,num_probes,count,batch_seeds.data(),
                    batch_moments.data(),groups,groups?saved_group.data():&dummy,
                    groups?batch_phase.data():&unused,orbitals_per_atom,norm_squared,color_period,
                    color_period>1?saved_color.data():&dummy,block_size,first!=0,bounded,
                    &center,&width,timing,error.data(),error.size());
                totals.recurrence+=timing[0];totals.reduction+=timing[1];totals.selection+=timing[2];
                totals.upload+=timing[3];totals.download+=timing[4];
                if(status)break;
                for(int p=0;p<count;++p)
                {
                  auto& request=saved_requests[first+p];auto& sample=request.sample;
                  sample.center=center;sample.half_width=width;
                  const auto begin=batch_moments.begin()+static_cast<std::size_t>(p)*_num_moments;
                  sample.moments.assign(begin,begin+_num_moments);
                  request.record=record;request.record.center=center;request.record.half_width=width;
                }
              }
              if(!status) {
                if(saved_requests.front().completed)
                  saved_requests.front().completed->store(true,std::memory_order_release);
                return totals;
              }
              // A later projector can expose a missed outlier. Replay every
              // projector of this K with identical seeds on the enclosing scale.
              if(status==3 && attempt==0 && kpm_k_safe_scale(snapshot.get()))
              {
                kpm_profile_scalar_note("KPM multi-GPU K queue: replay all K projectors on Gershgorin bounds");
                continue;
              }
              throw SolveFailedException(error.front()?error.data():kpm_error(status));
            }
            throw SolveFailedException("KPM K-queue bounds retry failed");
          });
          return {};
        }

        // CPU workers own independent raw CSR and prepared/symbolic Fortran
        // state. No provider, communicator, cache or shared probe RNG is used
        // on a compute worker.
        if(cpu_queue)
        {
          const std::size_t raw_bytes=rows.capacity()*sizeof(int)+columns.capacity()*sizeof(int)+
              values.capacity()*sizeof(libMesh::Complex);
          const std::size_t n=dimension,nnz=nonzeros,cap=256u*1024u*1024u;
          const std::size_t rhs=static_cast<std::size_t>(num_probes)*std::min(batch_limit,requests.size());
          const std::size_t lanes=rhs>=16?8:4,padded=((rhs+lanes-1)/lanes)*lanes;
          const std::size_t tiles=std::min(n,std::max<std::size_t>(1,(n+2*nnz+16383)/16384));
          const std::size_t recurrence=std::min(cap,std::max(
              padded*(32*n+8*static_cast<std::size_t>(_num_moments)+32*tiles+552),
              48*n*std::min<std::size_t>(16,rhs)));
          // Ordinary/classified packs or factor metadata, with at most
          // 64 KiB of row-sorting scratch after the cheap reuse screen.
          const std::size_t packing=std::min(cap,88*nnz+32*n+64u*1024u+8);
          // Raw replay copy, compacted/symbolic operators, actual padded RHS
          // workspace and optional pack; small K jobs do not reserve 512 MiB.
          const std::size_t task_bytes=raw_bytes+(n+1)*20+n*40+nnz*52+
              batch_limit*(phase_bytes+static_cast<std::size_t>(_num_moments)*sizeof(double))+
              recurrence+packing;
          if(cpu_queue->admit(dimension,_num_moments,task_bytes))
          {
            cpu_queue->reserve(task_bytes);
            struct CpuCsr {
              std::vector<int> rows,columns;
              std::vector<libMesh::Complex> values;
            };
            columns.resize(nonzeros);values.resize(nonzeros);
            auto raw=std::make_shared<CpuCsr>();
            raw->rows=std::move(rows);raw->columns=std::move(columns);raw->values=std::move(values);
            auto saved_requests=requests;
            auto saved_group=groups?group:std::vector<int>{};
            auto saved_color=std::move(color);
            cpu_queue->submit(task_bytes,static_cast<double>(num_probes)*projections,
                [this,raw,saved_requests,record,saved_group=std::move(saved_group),
                 saved_color=std::move(saved_color),dimension,nonzeros,num_probes,groups,orbitals_per_atom,
                 norm_squared,color_period,block_size,batch_limit,cells,bounds_seed,cpu_queue]
            {
              std::vector<std::int64_t> batch_seeds;
              std::vector<double> batch_moments;
              std::vector<libMesh::Complex> batch_phase;
              std::array<char,256> error{};int dummy=0;libMesh::Complex unused{};
              if (saved_requests.front().adaptive)
              {
                const auto& request=saved_requests.front();
                adaptive_csr(request.sample,request.seed,dimension,nonzeros,raw->rows.data(),
                    raw->columns.data(),raw->values.data(),block_size,1);
                request.record=record;
                request.record.center=request.sample.center;
                request.record.half_width=request.sample.half_width;
                if (request.completed) request.completed->store(true,std::memory_order_release);
                return;
              }
              // Keep original CSR for a whole-K replay if a later projector
              // exposes an eigenvalue outside the first batch's Lanczos scale.
              for(int attempt=0;attempt<2;++attempt)
              {
                auto matrix=*raw;
                struct OperatorScope {~OperatorScope(){kpm_release_operator();}} operator_scope;
                double first_center=0,first_width=0;
                bool replay=false;
                for(std::size_t first=0;first<saved_requests.size();first+=batch_limit)
                {
                  const int count=std::min(batch_limit,saved_requests.size()-first);
                  batch_seeds.resize(count);batch_moments.resize(static_cast<std::size_t>(_num_moments)*count);
                  batch_phase.resize(groups?_unfold_positions.size()*count:0);
                  for(int p=0;p<count;++p)batch_seeds[p]=saved_requests[first+p].seed;
                  if(groups)
                  {
                    const auto atoms=_unfold_positions.size();const double amplitude=1/std::sqrt(cells);
                    const auto make_phase=[&](std::size_t index,int)
                    {
                      const auto& request=saved_requests[first+index/atoms];
                      const double sign=request.time_reversed?-0.1:0.1;
                      batch_phase[index]=std::polar(amplitude,sign*(request.point*_unfold_positions[index%atoms]));
                    };
                    if(batch_phase.size()>=32768)
                      cpu_queue->chunks((batch_phase.size()+1023)/1024,[&](std::size_t chunk)
                      {
                        const auto end=std::min(batch_phase.size(),(chunk+1)*1024);
                        for(auto i=chunk*1024;i<end;++i)make_phase(i,0);
                      });
                    else for(std::size_t i=0;i<batch_phase.size();++i)make_phase(i,0);
                  }
                  double center=0,width=0;
                  const int status=kpm_compute_moments(dimension,nonzeros,matrix.rows.data(),
                      nonzeros?matrix.columns.data():&dummy,nonzeros?matrix.values.data():&unused,
                      _num_moments,num_probes,count,batch_seeds.data(),bounds_seed,&center,&width,
                      batch_moments.data(),0,static_cast<int>(_cpu_parallel),error.data(),error.size(),
                      groups,groups?saved_group.data():&dummy,groups?batch_phase.data():&unused,
                      orbitals_per_atom,norm_squared,attempt?0:_lanczos_steps,color_period,
                      color_period>1?saved_color.data():&dummy,block_size,
                      saved_requests.size()>batch_limit?(first==0?1:2):0,1,0.0,0.0);
                  if(status)throw SolveFailedException(error.front()?error.data():kpm_error(status));
                  if(!first){first_center=center;first_width=width;}
                  else if(center!=first_center || width!=first_width)
                  {
                    if(attempt)throw SolveFailedException("KPM CPU K-queue scale changed after enclosing-bounds retry");
                    replay=true;break;
                  }
                  for(int p=0;p<count;++p)
                  {
                    auto& request=saved_requests[first+p];auto& sample=request.sample;
                    sample.center=center;sample.half_width=width;
                    const auto begin=batch_moments.begin()+static_cast<std::size_t>(p)*_num_moments;
                    sample.moments.assign(begin,begin+_num_moments);
                    request.record=record;request.record.center=center;request.record.half_width=width;
                  }
                }
                if(!replay) {
                  if(saved_requests.front().completed)
                    saved_requests.front().completed->store(true,std::memory_order_release);
                  return;
                }
                kpm_profile_scalar_note("KPM CPU K queue: replay all K projectors on Gershgorin bounds");
              }
              throw SolveFailedException("KPM CPU K-queue bounds retry failed");
            });
            return {};
          }
        }

        double compute_begin=0, compute_end=0;
        const auto expansion = [&]
        {
          compute_begin = kpm_wall_seconds();
          if (requests.front().adaptive)
          {
            const auto& request=requests.front();
            if (!distributed)
              adaptive_csr(request.sample,request.seed,dimension,nonzeros,rows.data(),
                  columns.data(),values.data(),block_size,_gpu_devices);
            else
              adaptive_trace(request.sample,request.seed,int(numeric_ranks.size()),
                  [&](int,int count,auto& batch,auto& out,double& c,double& w)
              {
                kpm::MomentInput input;
                input.n=dimension; input.orders=_num_moments; input.probes=1; input.projections=count;
                input.groups=0; input.orbitals=dimension; input.cuda=_use_gpu;
                input.cpu=int(_cpu_parallel); input.lanczos=_lanczos_steps;
                input.period=1; input.block=block_size; input.bounds_seed=bounds_seed; input.trace=dimension;
                input.rows=&rows; input.columns=&columns; input.values=&values; input.seeds=&batch;
                input.group=&group; input.phase=&phase; input.color=&color;
                int action=1;
                comm.broadcast(action);
                kpm::mpi_moments(*numeric_comm,numeric_ranks,input,mpi_state,out.data(),c,w);
              });
            request.record=record;
            request.record.center=request.sample.center;
            request.record.half_width=request.sample.half_width;
            if (request.completed) request.completed->store(true,std::memory_order_release);
            compute_end=kpm_wall_seconds();
            return 0;
          }
          struct OperatorScope { ~OperatorScope(){kpm_release_operator();} } operator_scope;
          for(std::size_t first=0;first<requests.size();first+=batch_limit)
          {
            const int count=std::min(batch_limit,requests.size()-first);
            {
              kpm::PhaseTimer batch_preparation(kpm::Prepare);
              seeds.resize(count);moments.resize(static_cast<std::size_t>(_num_moments)*count);
              phase.resize(groups?_unfold_positions.size()*count:0);
              for(int p=0;p<count;++p)seeds[p]=requests[first+p].seed;
              if(groups)
              {
                const auto atoms=_unfold_positions.size();
                const double amplitude=1.0/std::sqrt(cells);
                // Disjoint phase entries: parallelize over atoms as well as
                // projectors, including a one-projector batch for a large H.
                // Keep probe seeds, relaxed positions and phase arithmetic unchanged.
                const auto make_phase=[&](std::size_t index,int)
                {
                  const auto& request=requests[first+index/atoms];
                  const double sign=request.time_reversed?-0.1:0.1;
                  phase[index]=std::polar(amplitude,sign*(request.point*_unfold_positions[index%atoms]));
                };
                if(phase.size()>=32768)
                  parallel_jobs(phase.size(),worker_count(phase.size()),make_phase);
                else
                  for(std::size_t index=0;index<phase.size();++index)make_phase(index,0);
              }
            }
            int result=0;
            if(distributed)
            {
              kpm::MomentInput input;
              input.n=dimension;input.orders=_num_moments;input.probes=num_probes;input.projections=count;
              input.groups=groups;input.orbitals=orbitals_per_atom;input.cuda=_use_gpu;
              input.cpu=static_cast<int>(_cpu_parallel);input.lanczos=_lanczos_steps;
              input.period=color_period;input.block=block_size;input.bounds_seed=bounds_seed;input.trace=norm_squared;
              input.rows=&rows;input.columns=&columns;input.values=&values;input.seeds=&seeds;
              input.group=&group;input.phase=&phase;input.color=&color;
              int action=1;comm.broadcast(action);
              kpm::mpi_moments(*numeric_comm,numeric_ranks,input,mpi_state,moments.data(),center,half_width);
            }
            else
              result=kpm_compute_moments(dimension, nonzeros, rows.data(),
                  nonzeros?columns.data():&unused_column, nonzeros?values.data():&unused_value,
                  _num_moments,num_probes,count,seeds.data(),bounds_seed,&center,&half_width,moments.data(),
                  _use_gpu,static_cast<int>(_cpu_parallel),error.data(),error.size(),groups,
                  groups?group.data():&no_group,groups?phase.data():&unused_value,orbitals_per_atom,
                  norm_squared,_lanczos_steps,color_period,color_period>1?color.data():&no_group,
                  block_size,requests.size()>batch_limit?(first==0?1:2):0,_gpu_devices,0.0,0.0);
            if(result){compute_end=kpm_wall_seconds();return result;}
            for(int p=0;p<count;++p)
            {
              auto& sample=requests[first+p].sample;
              sample.center=center;sample.half_width=half_width;
              const auto begin=moments.begin()+static_cast<std::size_t>(p)*_num_moments;
              sample.moments.assign(begin,begin+_num_moments);
              requests[first+p].record=record;
              requests[first+p].record.center=center;requests[first+p].record.half_width=half_width;
            }
          }
          if(!requests.empty() && requests.front().completed)
            requests.front().completed->store(true,std::memory_order_release);
          compute_end=kpm_wall_seconds();
          return 0;
        };
        int status = 0;
        bool use_worker = _pipeline_enabled && while_gpu && !_gpu_worker_failed &&
            (dimension >= 4096 || nonzeros >= 65536);
        if (use_worker && !_gpu_worker)
        {
          try
          {
            const int ordinal = _gpu_ordinal;
            int workers = 1;
#ifdef _OPENMP
            workers = std::max(1, omp_get_max_threads() / 2);
#endif
            // Transfer workspace ownership to the persistent compute thread;
            // otherwise an idle preceding LDOS/optical stage can occupy VRAM.
            kpm_profile_finish();
            _gpu_worker.reset(new kpm::TaskWorker([ordinal,workers]
            {
              if (kpm_set_worker_device(ordinal)) throw std::runtime_error("Cannot activate KPM compute-worker GPU.");
#ifdef _OPENMP
              omp_set_num_threads(workers);
#else
              (void)workers;
#endif
            }, [] { kpm_profile_finish(); }));
            // Validate worker context ownership before touching numeric CSR.
            _gpu_worker->submit([] { return 0; }).get();
          }
          catch (const std::exception& e)
          {
            _gpu_worker.reset();_gpu_worker_failed = true;use_worker = false;
            Messages::info("KPM GPU overlap disabled; continuing synchronously: " + std::string(e.what()));
          }
        }
        if (use_worker)
        {
          auto result = _gpu_worker->submit(expansion);
          // Ensure completion on every exit before captured CSR/probe data dies.
          struct Wait { std::future<int>& value; ~Wait(){if(value.valid())value.wait();} } wait{result};
          pipeline_started = 1;
          comm.broadcast(pipeline_started);
          pipeline_announced = true;
          std::exception_ptr assembly_error;
          const double begin = kpm_wall_seconds();
          try { while_gpu(); } catch (...) { assembly_error = std::current_exception(); }
          const double end = kpm_wall_seconds();
          status = result.get();
          kpm_profile_add(kpm::PipelineAssembly, end-begin);
          kpm_profile_add(kpm::PipelineOverlap,
              std::max(0.0, std::min(end,compute_end)-std::max(begin,compute_begin)));
          kpm_profile_count(kpm::PipelineJobs,1);
          if (assembly_error) std::rethrow_exception(assembly_error);
        }
        else status = expansion();
        moment_seconds += elapsed_seconds(start);
        if (status != 0)
          throw SolveFailedException(error.front() ? std::string(error.data()) : kpm_error(status));

        return {};
      };
      rejection = compute();
    }
    catch (const std::exception& error)
    {
      failure = error.what();
    }
    catch (...) { failure = "Unknown KPM moment preparation/compute failure."; }
  };
  if(mpi_tasks)mpi_tasks->root_operation(root_compute);
  else if(root)root_compute();
  if (distributed)
  {
    if (root)
    {
      int action=0;comm.broadcast(action);
    }
    else
    {
      for (;;)
      {
        int action=0;comm.broadcast(action);
        if (!action) break;
        double center=0.0, width=0.0;
        if(selected)
        {
          try { kpm::mpi_moments(*numeric_comm,numeric_ranks,kpm::MomentInput(),mpi_state,nullptr,center,width); }
          catch (const std::exception& e) { failure=e.what(); }
        }
      }
    }
  }
  if (while_gpu && !pipeline_announced)
  {
    comm.broadcast(pipeline_started);
    if (pipeline_started)
    {
      // Only provider/MPI work executes here; the compute worker never calls MPI.
      try { while_gpu(); } catch (const std::exception& e) { failure = e.what(); }
      catch (...) { failure = "Unknown Hamiltonian prefetch failure."; }
    }
  }
  if (while_gpu)
  {
    int origin = failure.empty() ? static_cast<int>(comm.size()) : static_cast<int>(comm.rank());
    comm.min(origin);
    if (origin < static_cast<int>(comm.size())) comm.broadcast(failure, origin);
  }
  else comm.broadcast(failure);
  if (!failure.empty())
    throw SolveFailedException(failure);
  comm.broadcast(rejection);
  return rejection;
}

void
Kpm::do_solve()
{
  _provider_sweep_ready = false;
  _unfold_group.clear();_unfold_positions.clear();
  _unfold_groups=0;_unfold_orbitals=0;_unfold_dimension=0;
  _prefetched = PrefetchedCsr();
  _gpu_worker.reset();
  _gpu_worker_failed = false;
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = (comm.rank() == 0);
  int thread_support = MPI_THREAD_SINGLE, main_thread = 0;
  kpm::moment_collective_guard(comm, [&]
  {
    if (MPI_Query_thread(&thread_support) != MPI_SUCCESS ||
        MPI_Is_thread_main(&main_thread) != MPI_SUCCESS)
      throw SolveFailedException("Cannot query MPI thread support for KPM.");
  });
  // Every rank uses a safe level, including embedded callers initialized
  // through MPI_Init (THREAD_SINGLE) rather than the command-line executable.
  comm.min(thread_support);
  const kpm::ThreadScope thread_scope(TiberCad::openmp_thread_budget(),
      thread_support >= MPI_THREAD_FUNNELED);
  kpm::TimingRun timing(root, [](const std::string& line) { Messages::info(line); });
  struct WorkerScope {
    std::unique_ptr<kpm::TaskWorker>& worker;PrefetchedCsr& prefetched;
    ~WorkerScope(){worker.reset();prefetched=PrefetchedCsr();}
  } worker_scope{_gpu_worker,_prefetched};
  int pipeline_ok = _use_gpu && _gpu_overlap && comm.size() == 1 &&
      main_thread && thread_support >= MPI_THREAD_FUNNELED;
  _moment_ranks.resize(comm.size());
  std::iota(_moment_ranks.begin(), _moment_ranks.end(), 0);
  comm.min(pipeline_ok);
  _pipeline_enabled = pipeline_ok != 0;
  if (_use_gpu && thread_support < MPI_THREAD_FUNNELED)
  {
    if (root && (_gpu_overlap || _gpu_devices != 1))
      Messages::info("KPM GPU worker overlap/multiple devices disabled: MPI provides THREAD_SINGLE.");
    _gpu_devices = 1;
  }
  const auto clean_empty_scratch = [&]
  {
    if (!root)
      return;
    const auto path = (std::filesystem::path(get_output_directory()) / "scratch").lexically_normal();
    if (path == std::filesystem::path(get_scratch_directory()).lexically_normal())
      ::rmdir(path.string().c_str());
  };

  const bool optical_stage = _plot_optical_transitions || _plot_optical_absorption ||
      _plot_spontaneous_emission || _plot_optical_gain;
  if (root && (optical_stage || _compute_dos || _compute_ldos || _plot_spectral_function))
  {
    Messages::info(_use_gpu ? "KPM moment backend: CUDA" : "KPM moment backend: CPU");
    if (!_use_gpu)
    {
      if (_compute_dos || _plot_spectral_function)
      {
        const char* mode = _cpu_parallel == CpuParallel::automatic ? "auto" :
            (_cpu_parallel == CpuParallel::probe ? "probe" : "block");
        Messages::info(std::string("KPM cpu_parallel = ") + mode);
      }
#ifdef _OPENMP
      report_openmp_affinity();
#endif
    }
  }
  if (_use_gpu && (optical_stage || _compute_dos || _compute_ldos || _plot_spectral_function))
  {
    std::string failure, device_description;
    {
      kpm::PhaseTimer initialization(kpm::GpuInit);
      try
      {
        const auto device = CudaRuntime::select_device();
        _gpu_ordinal = device.ordinal;
        device_description=CudaRuntime::describe(device);
        if (root) Messages::info(device_description);
        std::array<char, 1024> error{};
        if (kpm_check_cuda(error.data(), error.size()) != 0)
          failure = error.front() ? error.data() : "KPM CUDA backend is unavailable in this build.";
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
    }
    int origin=failure.empty()?static_cast<int>(comm.size()):static_cast<int>(comm.rank());
    comm.min(origin);
    if (origin<static_cast<int>(comm.size()))
    {
      comm.broadcast(failure,origin);
      throw SolveFailedException(failure);
    }
    if (comm.size()>1)
    {
      // A rank-local visible ordinal is not a physical GPU identity. Distinct
      // masks may each expose ordinal 0, including separate MIG instances.
      std::array<char,128> device{};
      if (kpm_device_identity(device.data(),device.size())) failure="Cannot identify selected CUDA device.";
      origin=failure.empty()?static_cast<int>(comm.size()):static_cast<int>(comm.rank());
      comm.min(origin);
      if(origin<static_cast<int>(comm.size()))
      {comm.broadcast(failure,origin);throw SolveFailedException(failure);}
      char node[MPI_MAX_PROCESSOR_NAME];int length=0;
      MPI_Get_processor_name(node,&length);
      const std::string identity=std::string(node,length)+":"+device.data();
      std::set<std::string> seen;
      _moment_ranks.clear();
      for (unsigned rank=0;rank<comm.size();++rank)
      {
        std::string id=comm.rank()==rank?identity:std::string();comm.broadcast(id,rank);
        std::string description=comm.rank()==rank?std::string(node,length)+": "+device_description:std::string();
        comm.broadcast(description,rank);
        if(seen.insert(id).second)
        {
          _moment_ranks.push_back(rank);
          if(root && rank>0)Messages::info("KPM MPI GPU worker rank "+std::to_string(rank)+" on "+description);
        }
      }
      if(root)Messages::info("KPM MPI CUDA workers: "+std::to_string(_moment_ranks.size())+
          " distinct GPU(s); duplicate GPU ranks assist provider assembly only.");
    }
  }
  if (root && comm.size()>1 && (_compute_dos || _plot_spectral_function))
    Messages::info("KPM MPI moments: "+std::to_string(_moment_ranks.size())+
        " worker rank(s); independent K tasks when enough K jobs are available, otherwise projector/probe splitting. "
        "Each task owns a complete H; numeric detail counters describe rank 0.");
  if (optical_stage)
    solve_optics();

  if (_compute_ldos)
    select_ldos_atoms();
  const bool density_stage = _compute_dos || _compute_ldos;
  const bool calculate_spectra = density_stage || _plot_spectral_function;
  if (!calculate_spectra && (!_write_k_mesh || optical_stage))
  {
    clean_empty_scratch();
    return;
  }
  const double prior_assembly = kpm_profile_value(kpm::Assembly);
  const auto start = KpmClock::now();
  std::vector<Tetrahedron> tetrahedra;
  const auto grid = (_compute_dos || _write_k_mesh) ? build_k_grid(tetrahedra) : std::vector<KPoint>();
  std::vector<Tetrahedron> ldos_tetrahedra;
  const auto ldos_grid = _compute_ldos ? build_k_grid(ldos_tetrahedra, true, local_spectra() ? "ldos" : "population") : std::vector<KPoint>();
  if (root)
  {
    if (_compute_dos) Messages::info("KPM DOS integration k-points: " + std::to_string(grid.size()));
    if (_compute_ldos) Messages::info("KPM LDOS integration k-points: " + std::to_string(ldos_grid.size()) +
        "; DOS sampling is unchanged.");
  }
  if (!calculate_spectra)
  {
    clean_empty_scratch();
    return;
  }

  if (_compute_ldos && !_compute_dos && !_plot_spectral_function &&
      (!local_energy_output() || ((!_use_tetrahedra || !local_spectra()) && _density_grid.custom)) &&
      _save_cache == CacheSaveMode::none && _load_cache_from.empty())
  {
    MomentCache unused;
    const auto energies = local_energy_output() ? energy_grid(unused) : std::vector<double>();
    double seconds = 0.0, ldos_output_seconds = 0.0;
    solve_ldos(ldos_grid, ldos_tetrahedra, unused, energies, seconds, ldos_output_seconds);
    if (root) Messages::info("KPM LDOS wall time (s): " + std::to_string(elapsed_seconds(start)) +
        "; moments " + std::to_string(seconds) + ", output " + std::to_string(ldos_output_seconds) +
        ". No separate stochastic DOS pass was needed.");
    clean_empty_scratch();
    return;
  }

  const auto path = _plot_spectral_function ? build_k_path() : std::vector<KPathPoint>();
  const double grid_seconds = elapsed_seconds(start);
  double moment_seconds = 0.0;
  double assembly_seconds = 0.0;
  double output_seconds = 0.0;

  if (root)
  {
#ifdef _OPENMP
    const std::string moment_workers = _use_gpu ? "" :
        "moments " + std::to_string(omp_get_max_threads()) + ", ";
    Messages::info("KPM OpenMP worker limits: " + moment_workers +
        "spectral reconstruction " + std::to_string(worker_count(std::max({grid.size(), path.size(), ldos_grid.size()}))));
#endif
  }

  struct MomentJob
  {
    kpm::MomentKey key;
    libMesh::Point point, scaled, folded;
    double cells;
    bool time_reversed;
    unsigned outputs = 0;
    bool ready = false;
    SpectrumMoments sample;
  };
  constexpr unsigned dos_output = 1u, spectral_output = 2u, ldos_output = 4u;
  // Jackson LDOS only needs a total trace to obtain automatic energy bounds
  // when DOS is absent. Tetrahedra also need the total spectrum at their vertices.
  const bool ldos_reference = _compute_ldos &&
      ((local_spectra() && _use_tetrahedra) || (local_energy_output() && !_density_grid.custom && !_compute_dos));
  std::map<kpm::MomentKey, std::size_t> job_indices;
  std::vector<MomentJob> jobs;
  const auto add_job = [&](const libMesh::Point& point, const libMesh::Point& scaled,
      const libMesh::Point& folded, double cells, unsigned output, bool time_reversed = false)
  {
    const auto key = moment_key(point, folded, cells, time_reversed);
    const auto [it, inserted] = job_indices.try_emplace(key, jobs.size());
    if (inserted)
      jobs.push_back({key, point, scaled, folded, cells, time_reversed, 0, false, {}});
    jobs[it->second].outputs |= output;
    return it->second;
  };

  std::vector<std::size_t> dos_jobs, spectral_jobs, ldos_jobs;
  if (_compute_dos)
    for (const auto& point : grid)
      dos_jobs.push_back(add_job(point.cartesian, point.scaled, point.cartesian, 0.0, dos_output));
  for (const auto& point : path)
    spectral_jobs.push_back(add_job(point.cartesian, point.scaled, point.folded, point.cells, spectral_output, point.time_reversed));
  if (ldos_reference)
    for (const auto& point : ldos_grid)
      ldos_jobs.push_back(add_job(point.cartesian, point.scaled, point.cartesian, 0.0, ldos_output));

  const auto root_operation = [&](const auto& operation)
  {
    std::string failure;
    if (root)
    {
      try
      {
        operation();
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
    }
    comm.broadcast(failure);
    if (!failure.empty())
      throw SolveFailedException(failure);
  };

  struct CacheSource
  {
    std::string path;
    kpm::MomentFileReader file;
    int dimension = 0;
    bool legacy=false;
    kpm::MomentKey checked_key{};
    std::array<double, 3> checked_k{};
  };
  CacheSource previous, explicit_input;
  kpm::MomentFileConfig config{};
  const auto cache_path = get_output_directory() + "/kpm_cache.bin";
  const bool save_requested = _save_cache != CacheSaveMode::none;
  bool save_enabled = save_requested;
  std::unique_ptr<kpm::MomentFileLock> lock;
  std::unique_ptr<kpm::MomentFileWriter> output;
  std::vector<int> reusable(jobs.size(), 0);

  root_operation([&]
  {
    explicit_input.path = _load_cache_from;
    if (!save_requested && explicit_input.path.empty())
      return;

    kpm::Fingerprint system;
    const auto provider_name = get_option("hamiltonian", std::string());
    const std::string provider_type = _hamiltonian->get_type();
    system.append(provider_name.data(), provider_name.size() + 1);
    system.append(provider_type.data(), provider_type.size() + 1);
    const auto* structure = _hamiltonian->get_atomistic_structure();
    if (structure != nullptr)
    {
      const auto& lattice = structure->get_lattice_vectors();
      for (int axis = 0; axis < 3; ++axis)
      {
        system.add(structure->is_periodic(axis));
        for (int component = 0; component < 3; ++component)
          system.add(lattice[axis](component));
      }
      for (const auto& atom : structure->get_structure_atoms())
      {
        const auto& specie = atom.get_specie().get_string();
        system.append(specie.data(), specie.size() + 1);
        system.add(atom.get_type());
        system.add(atom.get_label());
        const auto& position = atom.get_position();
        for (int axis = 0; axis < 3; ++axis)
          system.add(position(axis));
      }
    }
    const int backend = _use_gpu ? (_use_bsr ? 2 : 1) : 0;
    // Negative format markers distinguish per-k records from legacy global counts.
    // The existing journal codec stores a fixed number of doubles per record.
    const std::int64_t words=std::int64_t(_num_moments)+2+
        (_auto_probes ? 6+2LL*(_density_grid.points-1) : 0);
    if (words>std::numeric_limits<int>::max()) throw SolveFailedException("DOS cache payload too large");
    if (_auto_probes)
    {
      system.add(_num_moments);
      system.add(_density_grid.points);
      system.add(_density_grid.custom);
      if (_density_grid.custom) { system.add(_density_grid.lower); system.add(_density_grid.upper); }
    }
    config = {system.value(), _seed, _lanczos_steps, _colored_probes, int(words),
        _auto_probes ? -2 : -1, backend, 0};

    if (save_requested)
      lock = std::make_unique<kpm::MomentFileLock>(get_output_directory() + "/.kpm_cache.lock");
    if (_save_cache == CacheSaveMode::append)
    {
      namespace fs = std::filesystem;
      std::error_code error;
      const auto status = fs::symlink_status(cache_path, error);
      if (error && error != std::errc::no_such_file_or_directory)
        throw SolveFailedException("Cannot inspect KPM cache '" + cache_path + "' (" + error.message() + ").");
      if (fs::exists(status) || fs::is_symlink(status))
      {
        previous.path = cache_path;
        if (!explicit_input.path.empty() &&
            (fs::path(explicit_input.path).lexically_normal() == fs::path(cache_path).lexically_normal() ||
             fs::equivalent(explicit_input.path, cache_path, error)))
          explicit_input.path.clear();
      }
    }
  });

  // Assemble one randomly selected Hamiltonian per input file. Providers may
  // only know the current dimension after assembly.
  const auto check_cache = [&](CacheSource& source, bool append_target)
  {
    std::vector<double> k;
    std::string reason;
    root_operation([&]
    {
      if (source.path.empty())
        return;
      try
      {
        auto format=config;
        std::ifstream stream(source.path,std::ios::binary);
        kpm::MomentFileConfig header{};
        kpm::cache_header(stream,header);
        if (header.probes>0)
        {
          if (_auto_probes) throw std::runtime_error("legacy cache lacks per-bin sampling statistics");
          format.orders=_num_moments;
          format.probes=_num_probes;
          source.legacy=true;
        }
        if (_auto_probes && header.system!=config.system)
          throw std::runtime_error("adaptive DOS grid, moment count or Hamiltonian provider changed");
        kpm::timed_cache([&] { source.file.open(source.path, format); });
        std::mt19937 random(static_cast<std::mt19937::result_type>(_seed));
        std::size_t candidates=0;
        source.file.for_each_record([&](const kpm::MomentKey& key,const kpm::MomentFileRecord& record)
        {
          if(!record.has_coordinates())
            throw std::runtime_error("cache record is missing k-point coordinates");
          if(std::uniform_int_distribution<std::size_t>(1,++candidates)(random)!=1)return;
          source.checked_key=key;
          source.checked_k=record.folded_k;
        });
        if(!candidates)throw std::runtime_error("no k-point available for cache validation");
        std::vector<double> moments;
        kpm::timed_cache([&] { source.file.read(source.checked_key, moments); });
        k.assign(source.checked_k.begin(), source.checked_k.end());
      }
      catch (const std::exception& error)
      {
        reason = error.what();
      }
    });
    comm.broadcast(k);
    if (!k.empty())
    {
      const libMesh::Point point(k[0], k[1], k[2]);
      const auto* cached = root ? source.file.find(source.checked_key) : nullptr;
      SpectrumMoments sample;
      kpm::MomentFileRecord observed;
      try
      {
        reason = compute_moments(point, {{point, point, 0.0, _seed, sample, observed}},
            moment_seconds, 0, 0, cached);
        if (root && reason.empty())
          source.dimension = observed.dimension;
      }
      catch (const std::exception& error)
      {
        reason = error.what();
      }
    }

    root_operation([&]
    {
      if (source.path.empty())
        return;
      if (!reason.empty())
      {
        Messages::info("KPM cache unused from '" + source.path + "' (" + reason + ").");
        source.file.close();
        if (append_target)
        {
          save_enabled = false;
          Messages::info("KPM append skipped. The existing cache is intact.");
        }
      }
      else
        Messages::info("KPM cache validated at one k-point (Hamiltonian dimension " +
            std::to_string(source.dimension) + ") from '" + source.path + "'.");
    });
  };
  check_cache(previous, true);
  check_cache(explicit_input, false);

  _partial_output.clear();
  std::vector<std::string> partial_inputs;
  std::set<std::string> available_partials;
  std::vector<std::string> remove_after_sync;
  const auto cleanup_synced=[&] {
    for (const auto& path : remove_after_sync)
      if (std::remove(path.c_str())!=0 && errno!=ENOENT)
        Messages::warning("Could not remove intermediate DOS checkpoint "+path);
    remove_after_sync.clear();
  };
  root_operation([&]
  {
    const auto discover=[&](const std::string& path)
    {
      std::error_code ec;
      if (path.empty() || !std::filesystem::is_directory(path+".partial",ec)) return;
      // One directory scan avoids a network metadata lookup per k point.
      std::filesystem::directory_iterator it(path+".partial",ec), end;
      for (;!ec && it!=end;it.increment(ec))
        if (it->path().extension()==".bin") available_partials.insert(it->path().string());
      if (ec) Messages::warning("Cannot fully scan "+path+".partial: "+ec.message());
      partial_inputs.push_back(path);
    };
    if (_auto_probes)
    {
      if (_save_cache==CacheSaveMode::append) discover(cache_path);

      discover(explicit_input.path);
    }
    if (_checkpoint_interval>0 && save_enabled)
    {
      std::filesystem::create_directories(cache_path+".partial");
      kpm::cache_sync_directory(cache_path+".partial");
      _partial_output=std::filesystem::absolute(cache_path).string();

    }
  });
  if (_checkpoint_interval>0)
  {
    comm.broadcast(_partial_output);
    _partial_config=config;
    kpm::cache_config_fields(_partial_config,[&](auto& value){comm.broadcast(value);});
  }

  root_operation([&]
  {
    if (previous.dimension > 0 && explicit_input.dimension > 0 && previous.dimension != explicit_input.dimension)
    {
      Messages::info("KPM cache unused from '" + explicit_input.path + "' (Hamiltonian dimension differs from append target).");
      explicit_input.file.close();
      explicit_input.dimension = 0;
    }
    // Discovery inspects metadata only. Read and verify each payload once,
    // when its output stage is active, so other stages do not occupy RAM.
    const std::array<CacheSource*, 2> sources{&previous, &explicit_input};
    for (std::size_t i = 0; i < jobs.size(); ++i)
      for (std::size_t source = 0; source < sources.size(); ++source)
      {
        const auto& cache = *sources[source];
        if (cache.dimension > 0 && cache.file.find(jobs[i].key) != nullptr)
        {
          reusable[i] = static_cast<int>(source + 1);
          break;
        }
      }
    for (const auto& path : partial_inputs)
      for (const auto id : dos_jobs)
      {
        if (!reusable[id] && available_partials.count(partial_path(path,jobs[id].key)))
          reusable[id]=3;
      }
    if (!previous.path.empty() || !explicit_input.path.empty())
    {
      const auto hits = std::count_if(reusable.begin(), reusable.end(), [](int source) { return source != 0; });
      Messages::info("KPM cache candidates " + std::to_string(hits) + " k-points (payloads verified per stage), computing at least " +
          std::to_string(jobs.size() - hits) + " new k-points.");
    }
  });
  comm.broadcast(reusable);

  const auto save_record = [&](const kpm::MomentKey& key, const kpm::MomentFileRecord& record,
      SpectrumMoments& sample, bool copied=false)
  {
    // After publication only the mean moments are needed for observables.
    // Drop per-bin storage even on cache hits or disabled writes.
    auto statistics=std::move(sample.statistics);
    if (!save_enabled) return;
    if ((copied || previous.legacy) && previous.dimension > 0 && previous.file.find(key) != nullptr)
    {
      if (sample.wrote_partial && std::remove(partial_path(cache_path,key).c_str())!=0 && errno!=ENOENT)
        Messages::warning("Cannot remove redundant DOS checkpoint");
      return;
    }
    try
    {
      if (!output)
      {
        config.dimension = record.dimension;
        if (previous.legacy) { config.orders=_num_moments; config.probes=_num_probes; }
        if (previous.dimension > 0 && previous.dimension != config.dimension)
        {
          save_enabled = false;
          Messages::info("KPM append skipped (Hamiltonian dimension changed). The existing cache is intact.");
          return;
        }
        auto staging = kpm::timed_cache([&] { return std::make_unique<kpm::MomentFileWriter>(cache_path, config,
            previous.dimension > 0 ? &previous.file : nullptr); });
        output = std::move(staging);
      }
      std::vector<double> payload;
      if (sample.probes>0) payload=adaptive_payload(sample,sample.streak,statistics);
      else
      {
        payload=sample.moments;
        if (!previous.legacy)
        {
          payload.push_back(record.probe_count);
          payload.push_back(_num_probes);
          if (_auto_probes) payload.resize(config.orders);
        }
      }
      kpm::timed_cache([&] { output->append(key, record, payload); });
      if (sample.wrote_partial) remove_after_sync.push_back(partial_path(cache_path,key));
      if (output->synced()) cleanup_synced();
    }
    catch(const kpm::CacheIoError& error)
    {
      save_enabled=false;output.reset();
      Messages::info("WARNING: KPM cache saving disabled: "+std::string(error.what())+
          "; committed records retained; calculation continues.");
    }
  };

  unsigned pending = (_compute_dos ? dos_output : 0u) | (_plot_spectral_function ? spectral_output : 0u) |
      (_compute_ldos ? ldos_output : 0u);
  std::vector<double> dos_energies;
  const auto missing = [&](unsigned bit)
  {
    std::size_t count = 0;
    for (std::size_t i = 0; i < jobs.size(); ++i)
      if ((jobs[i].outputs & bit) && !jobs[i].ready && reusable[i] == 0)
        ++count;
    return count;
  };

  while (pending != 0)
  {
    const std::array<unsigned, 3> priority = _spectral_first ?
        std::array<unsigned, 3>{spectral_output, dos_output, ldos_output} :
        std::array<unsigned, 3>{dos_output, spectral_output, ldos_output};
    unsigned selected = 0;
    std::size_t best = std::numeric_limits<std::size_t>::max();
    for (const auto bit : priority)
    {
      if (!(pending & bit)) continue;
      // Preserve DOS-derived automatic energy bins without adding LDOS points
      // to the DOS quadrature. Explicit energy_window needs no such dependency.
      if (bit == ldos_output && local_energy_output() && (pending & dos_output) && !_density_grid.custom) continue;
      const auto remaining = bit == ldos_output && !ldos_reference ? ldos_grid.size() : missing(bit);
      if (selected == 0 || remaining < best) { selected = bit; best = remaining; }
    }
    // A shared scalar job must be sampled adaptively before any other output consumes it.
    if (_auto_probes && (pending & dos_output)) selected = dos_output;
    const bool dos_first = selected == dos_output;
    const bool spectral_first = selected == spectral_output;
    const bool ldos_first = selected == ldos_output;
    const auto& ids = dos_first ? dos_jobs : (spectral_first ? spectral_jobs : ldos_jobs);
    auto count = missing(selected);
    if (root)
    {
      if (ldos_first)
        kpm::progress("KPM LDOS k-points " + std::to_string(ldos_grid.size()) +
            (ldos_reference ? ", total-spectrum reference traces still to compute " + std::to_string(count) :
                ", no total-spectrum reference pass needed"));
      else
        kpm::progress(std::string("KPM ") + (dos_first ? "DOS" : "spectral function") +
            " k-points " + std::to_string(ids.size()) + ", still to compute " + std::to_string(count));
    }

    std::map<libMesh::Point, std::size_t> folded_indices;
    std::vector<std::vector<std::size_t>> folded_jobs;
    std::set<std::size_t> queued;

    for (const auto id : ids)
    {
      auto& job = jobs[id];
      if (job.ready)
        continue;
      if (reusable[id])
      {
        root_operation([&]
        {
          bool loaded = false;
          kpm::MomentFileRecord cached;
          const std::array<CacheSource*, 2> sources{&previous, &explicit_input};
          int local_count=0;
          std::uint64_t local_hash=0;
          const bool adaptive=dos_first && _auto_probes;
          const auto candidates=sources.size()+(adaptive?partial_inputs.size():0);
          for (std::size_t index=0; index<candidates; ++index)
          {
            const bool partial=index>=sources.size();
            CacheSource intermediate;
            auto& source=partial?intermediate:*sources[index];
            try
            {
              if (partial)
              {
                const auto path=partial_path(partial_inputs[index-sources.size()],job.key);
                if (!available_partials.count(path) || !std::filesystem::is_regular_file(path)) continue;
                source.file.open(path,config,false);
              }
              else if (!source.dimension) continue;
              const auto* record=source.file.find(job.key);
              if (!record || (loaded && record->hamiltonian!=cached.hamiltonian)) continue;
              SpectrumMoments x;
              kpm::timed_cache([&] { source.file.read(job.key, x.moments); });
              auto candidate=*record;
              x.partial=partial;
              x.center=candidate.center;
              x.half_width=candidate.half_width;
              if (source.legacy)
              {
                // Older colored files only give the requested lower bound.
                if (_colored_probes && save_enabled && !previous.legacy)
                  throw std::runtime_error("legacy colored cache lacks effective probe count");
                candidate.probe_count=_num_probes;
              }
              else
              {
                const double* meta=x.moments.data()+_num_moments;
                if (meta[0]<1 || meta[0]>std::numeric_limits<int>::max() || meta[0]!=std::floor(meta[0]))
                  throw std::runtime_error("invalid cached probe count");
                candidate.probe_count=int(meta[0]);
                if (dos_first && _auto_probes)
                {
                  if (meta[1]!=0 || meta[0]<2 || meta[0]>_max_vectors ||
                      meta[2]<0 || meta[2]>3 || meta[2]!=std::floor(meta[2]) ||
                      meta[6]!=(_density_grid.custom?_density_grid.lower:x.center-x.half_width) ||
                      meta[7]!=(_density_grid.custom?_density_grid.upper:x.center+x.half_width))
                    throw std::runtime_error("incompatible adaptive DOS count, grid or sampling mode");
                  x.statistics.assign(meta+8,meta+8+2u*(_density_grid.points-1));
                  if (std::any_of(x.statistics.begin()+(_density_grid.points-1),x.statistics.end(),
                                  [](double v){return v<0;}))
                    throw std::runtime_error("invalid cached DOS variance");
                  x.probes=candidate.probe_count;
                  x.cached_hash=candidate.hamiltonian;
                  x.streak=(meta[3]==_probe_abs && meta[4]==_probe_rel && meta[5]==_min_vectors)
                      ? int(meta[2]) : 0;
                  x.converged=x.streak==3 && x.probes>=_min_vectors;
                }
                else if (meta[1]!=_num_probes)
                  throw std::runtime_error("fixed probe count changed");
                if (_auto_probes)
                  std::vector<double>(x.moments.begin(),x.moments.begin()+_num_moments).swap(x.moments);
                else x.moments.resize(_num_moments);
              }
              if (partial && partial_inputs[index-sources.size()]==cache_path)
              {
                local_count=x.probes;
                local_hash=candidate.hamiltonian;
              }
              if (loaded && x.probes<=job.sample.probes) continue;
              cached=candidate;
              job.sample=std::move(x);
              reusable[id] = static_cast<int>(index + 1);
              loaded = true;
              if (!adaptive) break;
            }
            catch (const std::exception& error)
            {
              kpm::progress("KPM cache entry skipped (" + std::string(error.what()) +
                  " at " + moment_point_name(job.point) + ").");
            }
          }
          if (loaded)
          {
            job.sample.wrote_partial=local_count>0 && local_count<=job.sample.probes &&
                local_hash==cached.hamiltonian;
            job.sample.center = cached.center;
            job.sample.half_width = cached.half_width;
            // Keep output I/O errors outside the cache-read fallback.
            if (job.sample.partial || (job.sample.probes && !job.sample.converged && job.sample.probes<_max_vectors))
            {
              reusable[id]=0;
              kpm::progress("Resuming DOS at "+moment_point_name(job.point)+" after "+
                  std::to_string(job.sample.probes)+" probes.");
            }
            else save_record(job.key, cached, job.sample, reusable[id]==1 || !adaptive);
          }
          else
          {
            reusable[id] = 0;
            job.sample={};
          }
        });
        comm.broadcast(reusable[id]);
        job.ready = reusable[id] != 0;
      }
      if (!job.ready && queued.insert(id).second)
      {
        const auto [it, inserted] = folded_indices.try_emplace(job.folded, folded_jobs.size());
        if (inserted)
          folded_jobs.emplace_back();
        folded_jobs[it->second].push_back(id);
      }
    }

    count = 0;
    for (const auto& group : folded_jobs) count += group.size();

    if (root && spectral_first && !path.empty() && path.front().cells > 0.0)
      Messages::info("KPM unfolding Hamiltonians to compute: " + std::to_string(folded_jobs.size()) +
          " for " + std::to_string(count) + " reference k-points.");

    // Record storage outlives every callback, including on exceptional exits.
    std::vector<std::vector<kpm::MomentFileRecord>> group_records(folded_jobs.size());
    // Declared before queues: their destructors join all users of these flags.
    auto completed_groups=(save_requested && root)?
        std::make_unique<std::atomic<bool>[]>(folded_jobs.size()):nullptr;
    if(completed_groups)for(std::size_t i=0;i<folded_jobs.size();++i)completed_groups[i].store(false);
    std::vector<std::size_t> pending_cache_groups;
    std::unique_ptr<kpm::KQueue> k_queue;
    std::unique_ptr<kpm::CpuKQueue> cpu_queue;
    std::unique_ptr<kpm::MpiTasks> mpi_queue;
    const auto queue_start=KpmClock::now();
    const double assembly_before=kpm_profile_value(kpm::Assembly),moments_before=moment_seconds;
    if(_use_gpu && _gpu_devices!=1 && comm.size()==1 && thread_support>=MPI_THREAD_FUNNELED &&
        main_thread && _num_moments>=512 && folded_jobs.size()>1)
    {
      const int visible=kpm_k_device_count();
      if(visible>1)
      {
        // Old per-K/prefetch work is drained before the K queue owns contexts.
        _gpu_worker.reset();_prefetched=PrefetchedCsr();kpm_profile_finish();
        k_queue.reset(new kpm::KQueue(visible,_gpu_devices,static_cast<double>(count)*_num_probes));
      }
    }
    if(!_use_gpu && _cpu_parallel==CpuParallel::automatic && comm.size()==1 &&
        main_thread && !folded_jobs.empty())
    {
      if(thread_support>=MPI_THREAD_FUNNELED)
      {
        cpu_queue.reset(new kpm::CpuKQueue());
        if(!cpu_queue->eligible())cpu_queue.reset();
      }
      else Messages::info("KPM CPU K queue disabled: MPI provides THREAD_SINGLE.");
    }
    if(folded_jobs.size()>=_moment_ranks.size() && kpm::MpiTasks::eligible(comm,_moment_ranks))
    {
      _gpu_worker.reset();kpm_profile_finish();
      auto execute=[this,adaptive=dos_first && _auto_probes](kpm::MpiPacket& packet)
      {
        if (!adaptive) return kpm::run_scalar_mpi_task(packet);
        // Same scalar packet layout as run_scalar_mpi_task, one unprojected trace.
        auto& args=packet.integers;
        if (args.size()<13 || args[0]<1 || args[1]!=_num_moments || args[3]!=1 ||
            args[4]!=0 || args[9]!=1 || args[12]<0 || packet.seeds.size()!=(_partial_output.empty()?2u:10u) ||
            args.size()!=15+std::size_t(args[0])+args[12] || packet.values.size()!=std::size_t(args[12]))
          throw std::runtime_error("Invalid adaptive DOS MPI packet");
        SpectrumMoments sample;
        if (!_partial_output.empty())
        {
          if (packet.reals.size()<3) throw std::runtime_error("Missing MPI checkpoint coordinates");
          std::copy_n(packet.seeds.begin()+2,7,sample.checkpoint_key.begin());
          sample.checkpoint_record.hamiltonian=static_cast<std::uint64_t>(packet.seeds.back());
          sample.checkpoint_record.dimension=args[0];
          std::copy_n(packet.reals.end()-3,3,sample.checkpoint_record.folded_k.begin());
          packet.reals.resize(packet.reals.size()-3);
        }
        if (!packet.reals.empty())
        {
          const auto& data=packet.reals;
          if (data.size()!=4+std::size_t(_num_moments)+2u*(_density_grid.points-1))
            throw std::runtime_error("Invalid adaptive MPI restart payload");
          sample.probes=int(data[0]); sample.streak=int(data[1]);
          sample.center=data[2]; sample.half_width=data[3];
          sample.moments.assign(data.begin()+4,data.begin()+4+_num_moments);
          sample.statistics.assign(data.begin()+4+_num_moments,data.end());
        }
        int* rows=args.data()+13;
        adaptive_csr(sample,packet.seeds[1],args[0],args[12],rows,rows+args[0]+1,
            packet.values.data(),args[10],1);
        kpm::MpiPacket result;
        result.reals={sample.center,sample.half_width};
        result.reals.insert(result.reals.end(),sample.moments.begin(),sample.moments.end());
        result.integers={sample.probes,int(sample.converged),sample.streak,int(sample.wrote_partial)};
        result.reals.insert(result.reals.end(),sample.statistics.begin(),sample.statistics.end());
        return result;
      };
      mpi_queue=std::make_unique<kpm::MpiTasks>(comm,_moment_ranks,_use_gpu,_gpu_ordinal,execute);
      if(root)Messages::info("KPM MPI: dynamic independent-K tasks; one prepared K per worker rank.");
    }
    std::vector<std::size_t> group_order(folded_jobs.size());
    std::iota(group_order.begin(),group_order.end(),0);
    if(cpu_queue || mpi_queue)
      std::stable_sort(group_order.begin(),group_order.end(),[&](std::size_t a,std::size_t b)
      {return folded_jobs[a].size()>folded_jobs[b].size();});
    const auto persist_completed_groups=[&] {
      // Scan only submitted, not-yet-persisted groups. Queue admission bounds
      // this list; a large requested k-grid does not cause quadratic polling.
      for(auto it=pending_cache_groups.begin();it!=pending_cache_groups.end();) {
        const auto k=*it;
        if(!completed_groups[k].load(std::memory_order_acquire)){++it;continue;}
        for(std::size_t i=0;i<folded_jobs[k].size();++i) {
          auto& job=jobs[folded_jobs[k][i]];
          save_record(job.key,group_records[k][i],job.sample);
        }
        it=pending_cache_groups.erase(it);
      }
    };
    std::size_t computed = 0;
    for (const auto group_index:group_order)
    {
      const auto& group = folded_jobs[group_index];
      auto& records=group_records[group_index];records.resize(group.size());
      std::vector<MomentRequest> requests;
      requests.reserve(group.size());
      for (std::size_t i = 0; i < group.size(); ++i)
      {
        auto& job = jobs[group[i]];
        requests.push_back({job.point, job.scaled, job.cells, moment_seed(_seed, job.key),
            job.sample, records[i], job.time_reversed, completed_groups?&completed_groups[group_index]:nullptr, dos_first && _auto_probes});
      }
      std::function<void()> prefetch;
      if (!k_queue && !cpu_queue && _pipeline_enabled && group_index+1<folded_jobs.size())
      {
        const auto next = jobs[folded_jobs[group_index+1].front()].folded;
        prefetch = [&,next]
        {
          PrefetchedCsr prepared;
          prepared.point = next;
          prepared.dimension = assemble_csr(next,prepared.rows,prepared.columns,prepared.values);
          prepared.ready = true;
          _prefetched = std::move(prepared);
        };
      }
      if(save_requested && (k_queue || cpu_queue || mpi_queue))pending_cache_groups.push_back(group_index);
      compute_moments(jobs[group.front()].folded, requests, moment_seconds, computed, count,
          nullptr,prefetch,k_queue.get(),group_index,cpu_queue.get(),mpi_queue.get());
      computed += group.size();
      if(save_requested && (k_queue || cpu_queue || mpi_queue))root_operation(persist_completed_groups);
      if(!k_queue && !cpu_queue && !mpi_queue)
      {
        if(save_requested)root_operation([&]
        {
          for(std::size_t i=0;i<group.size();++i)
          {
            auto& job=jobs[group[i]];save_record(job.key,records[i],job.sample);
          }
        });
        for(const auto id:group)jobs[id].ready=true;
      }
    }
    if(k_queue || cpu_queue || mpi_queue)
    {
      if(mpi_queue)mpi_queue->root_operation([&]{mpi_queue->finish();Messages::info(mpi_queue->summary());});
      if(k_queue)k_queue->finish();
      if(cpu_queue)cpu_queue->finish();
      // Elapsed stage wall time includes overlapping assembly and compute;
      // count assembly once rather than adding the sum of worker times.
      moment_seconds=moments_before+std::max(0.0,elapsed_seconds(queue_start)-
          (kpm_profile_value(kpm::Assembly)-assembly_before));
      if(save_requested)root_operation([&]
      {
        persist_completed_groups();
      });
      for(const auto& group:folded_jobs)for(auto id:group)jobs[id].ready=true;
      mpi_queue.reset();
      k_queue.reset();
      cpu_queue.reset(); // join workers and restore the caller's OpenMP budget
    }

    pending &= ~selected;
    MomentCache samples;
    std::vector<double> energies;
    root_operation([&]
    {
      const auto output_start = KpmClock::now();

      for (std::size_t i = 0; i < ids.size(); ++i)
      {
        const auto& point = dos_first ? grid[i].cartesian :
            (spectral_first ? path[i].cartesian : ldos_grid[i].cartesian);
        samples.emplace(point, &jobs[ids[i]].sample);
      }
      if (!ldos_first || local_energy_output())
        energies = ldos_first && !dos_energies.empty() ? dos_energies : energy_grid(samples, spectral_first);
      if (dos_first)
      {
        dos_energies = energies;
        if (_auto_probes)
        {
          _dos_min=_max_vectors;
          _dos_max=0;
          for (const auto& entry : samples)
          {
            const auto& sample=*entry.second;
            _dos_min=std::min(_dos_min,sample.probes);
            _dos_max=std::max(_dos_max,sample.probes);
            if (!sample.converged)
              Messages::warning("KPM adaptive DOS reached max_vectors at "+moment_point_name(entry.first));
          }
          Messages::info("KPM adaptive DOS probes per k point: "+std::to_string(_dos_min)+
              " to "+std::to_string(_dos_max));
        }
        if (_plot_thermodynamics) write_thermodynamics(grid, samples);
        if (_plot_greens) write_greens_function(grid, samples, energies);
        if (_plot_dos)
        {
          write_dos(grid, tetrahedra, samples, energies);
          Messages::info("KPM DOS written to " + get_output_directory() + "/kpm_dos.dat");
        }
      }
      else if (spectral_first)
      {
        write_spectral_function(path, samples, energies);
        Messages::info("KPM spectral function written to " + get_output_directory() + "/kpm_A(k,E).dat");
      }
      if (output)try
      {
        kpm::timed_cache([&] { output->checkpoint(pending == 0); });
        cleanup_synced();
        if (pending == 0) Messages::info("KPM moments saved to " + cache_path + "; " + output->statistics());
        else kpm::progress("KPM cache checkpoint saved to " + cache_path);
      }
      catch(const kpm::CacheIoError& error)
      {
        save_enabled=false;output.reset();
        Messages::info("WARNING: KPM cache checkpoint failed: "+std::string(error.what())+
            "; calculation results remain available.");
      }
      output_seconds += elapsed_seconds(output_start);
    });

    if (ldos_first)
      solve_ldos(ldos_grid, ldos_tetrahedra, samples, energies, moment_seconds, output_seconds);

    for (const auto id : ids)
    {
      auto& job = jobs[id];
      job.outputs &= ~selected;
      if (job.outputs == 0)
        job.sample = {};
    }
    if (dos_first)
      std::vector<Tetrahedron>().swap(tetrahedra);
    if (ldos_first)
      std::vector<Tetrahedron>().swap(ldos_tetrahedra);
  }

  assembly_seconds = std::max(0.0, kpm_profile_value(kpm::Assembly) - prior_assembly);

  if (root && previous.dimension > 0 && save_enabled && !output)
    Messages::info("KPM cache already contains all requested k-points.");
  if (root)
    Messages::info("KPM wall times (s): k sampling " + std::to_string(grid_seconds) +
        ", assembly/export " + std::to_string(assembly_seconds) +
        ", moments " + std::to_string(moment_seconds) +
        ", output " + std::to_string(output_seconds) +
        ", other " + std::to_string(std::max(0.0, elapsed_seconds(start) -
            grid_seconds - assembly_seconds - moment_seconds - output_seconds +
            kpm_profile_value(kpm::PipelineAssembly))));
  clean_empty_scratch();
}

std::vector<double>
Kpm::energy_grid(const MomentCache& samples, bool spectral) const
{
  const auto& grid = spectral ? _spectral_grid : _density_grid;
  double lower = grid.lower;
  double upper = grid.upper;
  if (!grid.custom)
  {
    lower = std::numeric_limits<double>::infinity();
    upper = -lower;
    for (const auto& entry : samples)
    {
      const auto& sample = *entry.second;
      lower = std::min(lower, sample.center - sample.half_width);
      upper = std::max(upper, sample.center + sample.half_width);
    }
  }

  std::vector<double> energies(grid.points);
  for (int i = 0; i < grid.points; ++i)
  {
    const double fraction = double(i) / (grid.points - 1);
    energies[i] = (1.0 - fraction) * lower + fraction * upper;
    if (!std::isfinite(energies[i]) || (i > 0 &&
        (!(energies[i] > energies[i - 1]) || !std::isfinite(energies[i] - energies[i - 1]))))
      throw SolveFailedException("KPM requires distinct, finite energy bins.");
  }
  return energies;
}

namespace
{
void report_density_edges(const std::string& label, const std::vector<double>& energy,
    const std::vector<double>& spectrum, double guess, double threshold)
{
  if (energy.size() < 3 || energy.size() != spectrum.size() ||
      !(guess > energy.front() && guess < energy.back()))
  {
    Messages::warning("KPM " + label + " band-edge detection skipped: guess_midgap_energy must lie inside a sufficiently resolved energy grid.");
    return;
  }
  double vb = -std::numeric_limits<double>::infinity();
  double cb = std::numeric_limits<double>::infinity();
  const double floor = threshold * std::max(0.0, *std::max_element(spectrum.begin(), spectrum.end()));
  for (std::size_t begin = 1; begin + 1 < energy.size(); )
  {
    std::size_t end = begin;
    while (end + 1 < energy.size() && spectrum[end + 1] == spectrum[begin]) ++end;
    if (end + 1 < energy.size() && spectrum[begin] > 0.0 &&
        spectrum[begin] > spectrum[begin - 1] && spectrum[end] > spectrum[end + 1])
    {
      std::size_t left = begin, right = end;
      while (left > 0 && spectrum[left - 1] <= spectrum[left]) --left;
      while (right + 1 < spectrum.size() && spectrum[right + 1] <= spectrum[right]) ++right;
      if (spectrum[begin] - std::max(spectrum[left], spectrum[right]) > floor)
      {
        const double peak = 0.5 * (energy[begin] + energy[end]);
        if (peak <= guess || (energy[begin] <= guess && guess <= energy[end])) vb = std::max(vb, peak);
        if (peak >= guess || (energy[begin] <= guess && guess <= energy[end])) cb = std::min(cb, peak);
      }
    }
    begin = end + 1;
  }
  if (!std::isfinite(vb) || !std::isfinite(cb))
  {
    Messages::warning("KPM " + label + " band-edge estimate incomplete: no significant interior peak on one or both sides of guess_midgap_energy.");
    return;
  }
  std::ostringstream result;
  result << std::setprecision(10) << "KPM " << label << " peak estimate: VBE = "
         << vb << " eV, CBE = " << cb << " eV, gap = " << cb - vb
         << " eV (sampled spectrum; k locations and gap type undetermined).";
  Messages::info(result.str());
}
}

void
Kpm::write_dos(const std::vector<KPoint>& points, const std::vector<Tetrahedron>& tetrahedra,
    const MomentCache& samples, const std::vector<double>& energies)
{
  kpm::PhaseTimer reconstruction(kpm::Reconstruction);
  kpm::PhaseTimer compute(kpm::ScalarReconCompute);
  const int num_energies = static_cast<int>(energies.size());
  const int workers = worker_count(points.size());
  using EnergyVector = std::vector<double>;
  std::vector<double> idos_sum(num_energies);
  const auto* reference = points.empty() ? nullptr : samples.at(points.front().cartesian);
  const bool common_scale = reference && std::all_of(points.begin(), points.end(), [&](const KPoint& k)
  {
    const auto& sample = *samples.at(k.cartesian);
    // Exact equality: no mixing of different Chebyshev energy coordinates.
    return sample.center == reference->center && sample.half_width == reference->half_width;
  });
  if (common_scale)
  {
    std::vector<double> combined(_num_moments), unused(num_energies);
    for (const auto& k : points)
    {
      const auto& moments = samples.at(k.cartesian)->moments;
      for (int m = 0; m < _num_moments; ++m) combined[m] += k.weight * moments[m];
    }
    const int status = kpm_reconstruct_jackson(_num_moments, combined.data(),
        reference->center, reference->half_width, num_energies, energies.data(),
        unused.data(), idos_sum.data(), 2);
    if (status) throw SolveFailedException(kpm_error(status));
    kpm_profile_count(kpm::CommonDosReconstructions, 1);
  }
  else
  {
    std::vector<EnergyVector> idos_partials(workers, EnergyVector(num_energies));
    auto dos_work = idos_partials;
    auto idos_work = idos_partials;
    parallel_jobs(points.size(), workers, [&](std::size_t index, int worker)
    {
      const auto& k = points[index];
      const auto& sample = *samples.at(k.cartesian);
      auto& idos = idos_work[worker];
      const int status = kpm_reconstruct_jackson(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, num_energies, energies.data(), dos_work[worker].data(), idos.data(), 2);
      if (status) throw SolveFailedException(kpm_error(status));
      for (int i = 0; i < num_energies; ++i) idos_partials[worker][i] += k.weight * idos[i];
    });
    for (int worker = 0; worker < workers; ++worker)
      for (int i = 0; i < num_energies; ++i) idos_sum[i] += idos_partials[worker][i];
  }

  compute.stop();
  if (_use_tetrahedra)
  {
    const auto start = KpmClock::now();
    write_tetrahedron_dos(points, tetrahedra, samples, energies, idos_sum);
    Messages::info("KPM tetrahedron post-processing (s): " + std::to_string(elapsed_seconds(start)));
    return;
  }

  if (_detect_band_gap)
  {
    std::vector<double> centers, density;
    for (std::size_t j = 1; j < energies.size(); ++j)
    {
      const double width = energies[j] - energies[j - 1];
      centers.push_back(energies[j - 1] + 0.5 * width);
      density.push_back(std::max(0.0, idos_sum[j] - idos_sum[j - 1]) / width);
    }
    report_density_edges("DOS (Jackson)", centers, density, _guess_midgap_energy, _band_edge_peak_threshold);
  }

  kpm::PhaseTimer file_time(kpm::ScalarFileOutput);
  const auto filename = get_output_directory() + "/kpm_dos.dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << "# Chebyshev KPM with Jackson damping\n"
         << "# moments " << _num_moments << ((_colored_probes || _auto_probes) ? " minimum_probes " : " probes ")
         << (_auto_probes ? std::to_string(_dos_min)+" max_probes "+std::to_string(_dos_max) :
             std::to_string(_num_probes)) << " seed " << _seed
         << " k_points " << points.size() << '\n'
         << "# Energy midpoint (eV)   Jackson DOS (states/eV)\n"
         << "# Energy_eV Jackson_DOS\n";
  for (std::size_t j = 1; j < energies.size(); ++j)
  {
    const double width = energies[j] - energies[j - 1];
    const double dos = std::max(0.0, idos_sum[j] - idos_sum[j - 1]) / width;
    output << energies[j - 1] + 0.5 * width << ' ' << dos << '\n';
  }
  output.close();
  if (!output)
    throw SolveFailedException("Cannot finish writing '" + filename + "'.");
}

void
Kpm::write_spectral_function(const std::vector<KPathPoint>& path, const MomentCache& samples,
    const std::vector<double>& energies)
{
  kpm::PhaseTimer reconstruction(kpm::Reconstruction);
  const int num_energies = static_cast<int>(energies.size());
  const auto file_started=KpmClock::now();
  const auto filename = get_output_directory() + "/kpm_A(k,E).dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << (path.front().cells > 0.0 ? "# Unfolded spectral function" : "# Spectral function")
         << " from Chebyshev KPM with Jackson damping\n"
         << "# k distance (nm^-1)   Energy (eV)   A(k,E) (states/eV)   kx   ky   kz (nm^-1)\n";

  kpm_profile_add(kpm::ScalarFileOutput,elapsed_seconds(file_started));
  const bool detect_gap = _detect_band_gap &&
      _guess_midgap_energy > energies.front() && _guess_midgap_energy < energies.back();
  if (_detect_band_gap && !detect_gap)
    Messages::warning("KPM band-edge detection skipped: guess_midgap_energy must lie inside the spectral energy grid.");
  std::vector<double> valence, conduction;
  if (detect_gap)
  {
    valence.assign(path.size(), -std::numeric_limits<double>::infinity());
    conduction.assign(path.size(), std::numeric_limits<double>::infinity());
  }

  // Reconstruct bounded batches in parallel and write them in path order.
  const int workers = worker_count(path.size());
  std::vector<std::vector<double>> dos(workers, std::vector<double>(num_energies));
  auto idos = dos;
  for (std::size_t first = 0; first < path.size(); )
  {
    const auto count = std::min<std::size_t>(workers, path.size() - first);
    kpm::PhaseTimer compute(kpm::ScalarReconCompute);
    parallel_jobs(count, workers, [&](std::size_t i, int worker)
    {
      const auto& sample = *samples.at(path[first + i].cartesian);
      const int status = kpm_reconstruct_jackson(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, num_energies, energies.data(), dos[i].data(), idos[worker].data(), 1);
      if (status != 0)
        throw SolveFailedException(kpm_error(status));
    });

    compute.stop();
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto& point = path[first + i];
      if (detect_gap)
      {
        kpm::PhaseTimer edges(kpm::ScalarBandEdges);
        // Treat a flat-topped maximum as one peak. Grid endpoints cannot
        // establish a local maximum because one side of the peak is missing.
        const auto& spectrum = dos[i];
        const double peak_floor = _band_edge_peak_threshold *
            std::max(0.0, *std::max_element(spectrum.begin(), spectrum.end()));
        for (std::size_t begin = 1; begin + 1 < energies.size(); )
        {
          std::size_t end = begin;
          while (end + 1 < energies.size() && spectrum[end + 1] == spectrum[begin])
            ++end;
          if (end + 1 < energies.size() && spectrum[begin] > 0.0 &&
              spectrum[begin] > spectrum[begin - 1] && spectrum[end] > spectrum[end + 1])
          {
            // Jackson tails have small positive oscillatory maxima inside a
            // gap. Require contrast above the adjacent valleys to distinguish
            // resolved peaks from these ripples and from a smooth background.
            std::size_t left = begin, right = end;
            while (left > 0 && spectrum[left - 1] <= spectrum[left])
              --left;
            while (right + 1 < spectrum.size() && spectrum[right + 1] <= spectrum[right])
              ++right;
            const double contrast = spectrum[begin] - std::max(spectrum[left], spectrum[right]);
            if (contrast <= peak_floor)
            {
              begin = end + 1;
              continue;
            }
            const double peak = 0.5 * (energies[begin] + energies[end]);
            if (peak <= _guess_midgap_energy ||
                (energies[begin] <= _guess_midgap_energy && _guess_midgap_energy <= energies[end]))
              valence[first + i] = std::max(valence[first + i], peak);
            if (peak >= _guess_midgap_energy ||
                (energies[begin] <= _guess_midgap_energy && _guess_midgap_energy <= energies[end]))
              conduction[first + i] = std::min(conduction[first + i], peak);
          }
          begin = end + 1;
        }
      }
      kpm::PhaseTimer writing(kpm::ScalarFileOutput);
      for (int j = 0; j < num_energies; ++j)
        output << point.distance << ' ' << energies[j] << ' ' << dos[i][j] << ' '
               << point.cartesian(0) << ' ' << point.cartesian(1) << ' ' << point.cartesian(2) << '\n';
      output << '\n';
    }
    first += count;
  }
  const auto close_started=KpmClock::now();
  output.close();
  kpm_profile_add(kpm::ScalarFileOutput,elapsed_seconds(close_started));
  if (!output)
    throw SolveFailedException("Cannot finish writing '" + filename + "'.");
  if (detect_gap) {
    kpm::PhaseTimer edges(kpm::ScalarBandEdges);
    report_spectral_gap(path, energies, valence, conduction);
  }
}

void
Kpm::report_spectral_gap(const std::vector<KPathPoint>& path,
    const std::vector<double>& energies, const std::vector<double>& valence,
    const std::vector<double>& conduction) const
{
  const auto v = static_cast<std::size_t>(std::max_element(valence.begin(), valence.end()) - valence.begin());
  const auto c = static_cast<std::size_t>(std::min_element(conduction.begin(), conduction.end()) - conduction.begin());
  if (!std::isfinite(valence[v]) || !std::isfinite(conduction[c]))
  {
    Messages::warning("KPM band-edge detection incomplete: no significant interior spectral peak on one or both sides of guess_midgap_energy. Check the energy window, resolution and band_edge_peak_threshold.");
    return;
  }
  double step = 0.0;
  for (std::size_t i = 1; i < energies.size(); ++i)
    step = std::max(step, energies[i] - energies[i - 1]);
  const double tolerance = 2.0 * step;
  const double gap = conduction[c] - valence[v];
  const auto describe = [&](std::size_t index, double energy)
  {
    std::ostringstream text;
    const auto& k = path[index].scaled;
    text << std::setprecision(10) << "E = " << energy << " eV at k = ("
         << k(0) << ", " << k(1) << ", " << k(2) << ")";
    return text.str();
  };
  Messages::info("VBE: " + describe(v, valence[v]));
  Messages::info("CBE: " + describe(c, conduction[c]));
  const auto report_gap = [&](const char* type)
  {
    std::ostringstream text;
    text << std::setprecision(10) << "Gap: E = " << gap << " eV (" << type << ")";
    Messages::info(text.str());
  };
  if (std::abs(valence[v] - _guess_midgap_energy) <= tolerance &&
      std::abs(conduction[c] - _guess_midgap_energy) <= tolerance)
  {
    report_gap("unresolved");
    Messages::warning("KPM guess_midgap_energy may lie outside a gap: both nearest peaks are within two energy-grid steps of the guess. Gap type is unresolved.");
    return;
  }
  if (gap <= tolerance)
  {
    report_gap("unresolved");
    Messages::warning("KPM spectral gap is unresolved at the current energy-grid resolution.");
    return;
  }

  // Include all near-degenerate edge candidates. A common sampled k supports
  // a direct gap within the energy-grid tolerance, even if the absolute
  // extrema occur at different nodes because of rounding or stochastic noise.
  std::vector<std::size_t> v_nodes, c_nodes;
  for (std::size_t i = 0; i < path.size(); ++i)
  {
    if (valence[v] - valence[i] <= tolerance)
      v_nodes.push_back(i);
    if (conduction[i] - conduction[c] <= tolerance)
      c_nodes.push_back(i);
    if (std::isfinite(valence[i]) && std::isfinite(conduction[i]) &&
        conduction[i] - valence[i] - gap <= tolerance)
    {
      report_gap("direct");
      return;
    }
  }
  for (const auto vi : v_nodes)
    for (const auto ci : c_nodes)
      if (vi + 1 == ci || ci + 1 == vi)
      {
        report_gap("unresolved");
        Messages::warning("KPM direct/indirect classification is unresolved on the k-grid: near-edge candidates occupy neighboring path nodes.");
        return;
      }
  report_gap("indirect");
}

std::vector<Kpm::GapInterval>
Kpm::find_tetrahedron_gaps(const std::vector<KPoint>& points, const MomentCache& samples) const
{
  // Reject a gap candidate if any vertex has appreciable spectral weight in it.
  constexpr double mass_floor = 1e-3;
  constexpr double min_group_mass = 0.25;
  const double width_factor = std::acos(-1.0) / _num_moments;
  double lower = std::numeric_limits<double>::infinity();
  double upper = -lower;
  double smallest_width = lower;
  double largest_width = 0.0;
  for (const auto& point : points)
  {
    const auto& sample = *samples.at(point.cartesian);
    lower = std::min(lower, sample.center - sample.half_width);
    upper = std::max(upper, sample.center + sample.half_width);
    const double width = width_factor * sample.half_width;
    smallest_width = std::min(smallest_width, width);
    largest_width = std::max(largest_width, width);
  }

  std::vector<GapInterval> candidates;
  double min_gap_width = 0.25 * largest_width;
  if (_detect_band_gap)
  {
    if (!(_guess_midgap_energy > lower && _guess_midgap_energy < upper))
      throw SolveFailedException("KPM guess_midgap_energy must lie inside the full spectral bounds for tetrahedron partitioning.");
    // A user hint partitions spectral weight; it does not assert an empty
    // interval. Keep Jackson tails on their respective sides and never join
    // quantile ranks across the VB/CB boundary.
    return {{_guess_midgap_energy, _guess_midgap_energy}};
  }
  {
    // Oversample the Jackson resolution using all the available moments.
    const int bins = static_cast<int>(std::clamp(std::ceil(8.0 * (upper - lower) / smallest_width),
        2048.0, 65536.0));
    const double spacing = (upper - lower) / bins;
    min_gap_width = std::max(min_gap_width, 2.0 * spacing);
    std::vector<double> energies(bins + 1);
    for (int i = 0; i <= bins; ++i)
    {
      const double fraction = static_cast<double>(i) / bins;
      energies[i] = (1.0 - fraction) * lower + fraction * upper;
    }

    const int workers = worker_count(points.size());
    struct GapScan
    {
      std::vector<double> left, right, bin_mass, idos;
    };
    const std::vector<double> infinite(bins, std::numeric_limits<double>::infinity());
    std::vector<GapScan> scans(workers, {infinite, infinite,
        std::vector<double>(bins), std::vector<double>(bins + 1)});
    parallel_jobs(points.size(), workers, [&](std::size_t index, int worker)
    {
      const auto& sample = *samples.at(points[index].cartesian);
      auto& scan = scans[worker];
      const int status = kpm_sample_idos(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, bins + 1, energies.data(), scan.idos.data());
      if (status != 0)
        throw SolveFailedException(kpm_error(status));

      // Keep the mass threshold comparable when the scan bins get narrower.
      const double mass_scale = std::max(1.0, width_factor * sample.half_width / spacing);
      for (int i = 0; i < bins; ++i)
      {
        scan.left[i] = std::min(scan.left[i], scan.idos[i]);
        scan.right[i] = std::min(scan.right[i], sample.moments.front() - scan.idos[i + 1]);
        scan.bin_mass[i] = std::max(scan.bin_mass[i], mass_scale * (scan.idos[i + 1] - scan.idos[i]));
      }
    });

    auto& combined = scans.front();
    for (int worker = 1; worker < workers; ++worker)
      for (int i = 0; i < bins; ++i)
      {
        combined.left[i] = std::min(combined.left[i], scans[worker].left[i]);
        combined.right[i] = std::min(combined.right[i], scans[worker].right[i]);
        combined.bin_mass[i] = std::max(combined.bin_mass[i], scans[worker].bin_mass[i]);
      }

    int start = 0;
    for (int i = 0; i <= bins; ++i)
    {
      if (i < bins && combined.bin_mass[i] <= mass_floor &&
          combined.left[i] >= min_group_mass && combined.right[i] >= min_group_mass)
        continue;

      if (i > start && energies[i] - energies[start] >= min_gap_width)
        candidates.push_back({energies[start], energies[i]});
      start = i + 1;
    }
  }

  std::vector<GapInterval> gaps;
  std::vector<double> previous_counts(points.size(), 0.0), counts(points.size());
  const auto resolved = [&](const GapInterval& gap)
  {
    if (!(gap.upper > gap.lower))
      return false;
    const std::array<double, 2> bounds{gap.lower, gap.upper};
    for (std::size_t i = 0; i < points.size(); ++i)
    {
      const auto& sample = *samples.at(points[i].cartesian);
      std::array<double, 2> dos, idos;
      const int status = kpm_reconstruct_dos(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, 2, bounds.data(), dos.data(), idos.data());
      if (status != 0)
        throw SolveFailedException(kpm_error(status));
      if (idos[0] - previous_counts[i] < min_group_mass ||
          sample.moments.front() - idos[1] < min_group_mass || idos[1] - idos[0] > mass_floor)
        return false;
      counts[i] = idos[1];
    }
    return true;
  };

  for (auto candidate : candidates)
  {
    if (!resolved(candidate))
    {
      const double half_width = 0.5 * min_gap_width;
      if (candidate.upper - candidate.lower <= min_gap_width)
        continue;
      const double center = 0.5 * candidate.lower + 0.5 * candidate.upper;
      candidate = {center - half_width, center + half_width};
      if (!resolved(candidate))
        continue;
    }
    gaps.push_back(candidate);
    previous_counts.swap(counts);
  }
  return gaps;
}

void
Kpm::write_tetrahedron_dos(const std::vector<KPoint>& points,
    const std::vector<Tetrahedron>& tetrahedra, const MomentCache& samples,
    const std::vector<double>& energies, const std::vector<double>& reference_idos)
{
  const auto gaps = find_tetrahedron_gaps(points, samples);
  const int num_gaps = static_cast<int>(gaps.size());
  const int num_intervals = num_gaps + 1;
  std::vector<double> gap_lower, gap_upper;
  for (const auto& gap : gaps)
  {
    gap_lower.push_back(gap.lower);
    gap_upper.push_back(gap.upper);
  }
  const double states = samples.at(points.front().cartesian)->moments.front();
  const int num_quantiles = _tetrahedron_quantiles > 0 ? _tetrahedron_quantiles :
      static_cast<int>(std::clamp(4.0 * states, 128.0, 1024.0));

  struct VertexSpectrum
  {
    std::vector<double> quantiles;
    std::vector<double> masses;
  };
  std::vector<VertexSpectrum> spectra(points.size());
  std::map<libMesh::Point, std::size_t> point_indices;
  for (std::size_t i = 0; i < points.size(); ++i)
    point_indices.emplace(points[i].cartesian, i);

  const double unused_gap = 0.0;
  parallel_jobs(points.size(), worker_count(points.size()), [&](std::size_t i, int)
  {
    const auto& sample = *samples.at(points[i].cartesian);
    auto& spectrum = spectra[i];
    spectrum.quantiles.resize(static_cast<std::size_t>(num_quantiles) * num_intervals);
    spectrum.masses.resize(num_intervals);
    const int status = kpm_spectral_quantiles(_num_moments, sample.moments.data(),
        sample.center, sample.half_width, num_quantiles, num_gaps,
        gaps.empty() ? &unused_gap : gap_lower.data(), gaps.empty() ? &unused_gap : gap_upper.data(),
        spectrum.quantiles.data(), spectrum.masses.data());
    if (status != 0)
      throw SolveFailedException(kpm_error(status));
  });

  double volume = 0.0;
  std::size_t tetrahedron_count = 0;
  for (const auto& tetrahedron : tetrahedra)
  {
    volume += tetrahedron.volume;
    tetrahedron_count += tetrahedron.multiplicity;
  }
  if (!(volume > 0.0) || !std::isfinite(volume))
    throw SolveFailedException("Invalid total volume of KPM k-space tetrahedra.");

  struct TetrahedronPartial
  {
    std::vector<double> idos, tail;
    double below_range = 0.0;
    double total_weight = 0.0;
  };
  const int workers = worker_count(tetrahedra.size());
  const std::vector<double> zeros(energies.size());
  std::vector<TetrahedronPartial> partials(workers, {zeros, zeros});
  const auto& indices = point_indices;
  parallel_jobs(tetrahedra.size(), workers, [&](std::size_t index, int worker)
  {
    const auto& tetrahedron = tetrahedra[index];
    auto& partial = partials[worker];
    std::array<const VertexSpectrum*, 4> vertices;
    for (std::size_t v = 0; v < vertices.size(); ++v)
    {
      const auto it = indices.find(tetrahedron.vertices[v]);
      if (it == indices.end())
        throw SolveFailedException("A tetrahedron vertex is missing from the KPM quadrature.");
      vertices[v] = &spectra[it->second];
    }

    const double vertex_weight = 0.25 * (tetrahedron.volume / volume);
    for (int interval = 0; interval < num_intervals; ++interval)
    {
      double mass = 0.0;
      for (const auto* vertex : vertices)
        mass += vertex_weight * vertex->masses[interval];
      partial.total_weight += mass;
      const double weight = mass / num_quantiles;
      const auto first = static_cast<std::size_t>(interval) * num_quantiles;
      for (int rank = 0; rank < num_quantiles; ++rank)
      {
        const auto q = first + rank;
        std::array<double, 4> knots{vertices[0]->quantiles[q], vertices[1]->quantiles[q],
            vertices[2]->quantiles[q], vertices[3]->quantiles[q]};
        std::sort(knots.begin(), knots.end());
        if (knots.back() <= energies.front())
        {
          partial.below_range += weight;
          continue;
        }
        if (knots.front() > energies.back())
          continue;

        // Evaluate only the changing part. Add constant tails with a
        // single prefix sum after integrating all tetrahedra.
        const auto begin = std::lower_bound(energies.begin(), energies.end(), knots.front());
        const auto end = std::lower_bound(begin, energies.end(), knots.back());
        const auto offset = begin - energies.begin();
        if (begin != end)
          kpm_add_tetrahedron_idos(knots.data(), weight, static_cast<int>(end - begin),
              energies.data() + offset, partial.idos.data() + offset);
        if (end != energies.end())
          partial.tail[end - energies.begin()] += weight;
      }
    }
  });

  std::vector<double> tetrahedron_idos(energies.size());
  std::vector<double> tails(energies.size());
  double below_range = 0.0;
  double total_weight = 0.0;
  for (const auto& partial : partials)
  {
    below_range += partial.below_range;
    total_weight += partial.total_weight;
    for (std::size_t i = 0; i < energies.size(); ++i)
    {
      tetrahedron_idos[i] += partial.idos[i];
      tails[i] += partial.tail[i];
    }
  }
  double tail = 0.0;
  for (std::size_t i = 0; i < energies.size(); ++i)
  {
    tail += tails[i];
    tetrahedron_idos[i] += tail;
  }

  if (_detect_band_gap)
  {
    std::vector<double> centers, density;
    for (std::size_t j = 1; j < energies.size(); ++j)
    {
      const double width = energies[j] - energies[j - 1];
      centers.push_back(energies[j - 1] + 0.5 * width);
      density.push_back(std::max(0.0, tetrahedron_idos[j] - tetrahedron_idos[j - 1]) / width);
    }
    report_density_edges("DOS (tetrahedron)", centers, density, _guess_midgap_energy, _band_edge_peak_threshold);
  }
  Messages::info("KPM tetrahedra integrated: " + std::to_string(tetrahedron_count));
  const auto filename = get_output_directory() + "/kpm_dos.dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << "# Linear tetrahedron DOS from KPM spectral quantiles\n"
         << "# tetrahedra " << tetrahedron_count << " k_points " << points.size()
         << " quantiles_per_interval " << num_quantiles << '\n'
         << "# total spectral weight (states) " << total_weight << '\n';
  output << "# Gap split energies (eV)";
  for (const auto& gap : gaps)
    output << ' ' << 0.5 * gap.lower + 0.5 * gap.upper;
  output << '\n' << "# Gap partition intervals (eV)";
  for (const auto& gap : gaps)
    output << " [" << gap.lower << ", " << gap.upper << ']';
  output << '\n';
  output << "# Energy midpoint (eV)   Jackson DOS (states/eV)   Tetrahedron DOS (states/eV)"
         << "   Tetrahedron IDOS at upper bin edge (states)\n";
  for (std::size_t j = 1; j < energies.size(); ++j)
  {
    const double width = energies[j] - energies[j - 1];
    const double tetrahedron_dos = std::max(0.0, tetrahedron_idos[j] - tetrahedron_idos[j - 1]) / width;
    const double reference_dos = std::max(0.0, reference_idos[j] - reference_idos[j - 1]) / width;
    output << energies[j - 1] + 0.5 * width << ' ' << reference_dos << ' '
           << tetrahedron_dos << ' ' << below_range + tetrahedron_idos[j] << '\n';
  }
  output.close();
  if (!output)
    throw SolveFailedException("Cannot finish writing '" + filename + "'.");
}


void
Kpm::select_ldos_atoms()
{
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = comm.rank() == 0;
  std::string failure;
  if (root)
  {
    try
    {
      const auto* structure = _hamiltonian->get_atomistic_structure();
      if (_hamiltonian->get_type() != "empirical_tb" || !structure)
        throw SolveFailedException("KPM atom-resolved LDOS requires an atomistic empirical_tb Hamiltonian.");
      const auto& atoms = structure->get_structure_atoms();
      if (atoms.empty() || atoms.size() != structure->get_N_without_H())
        throw SolveFailedException("KPM LDOS requires an ETB structure without hydrogen passivation.");
      const auto warn = [&](const std::string& entry)
      {
        if (root) Messages::info("WARNING: KPM ldos_atom_list ignored missing/invalid atoms in '" + entry +
            "'; valid matches, if any, were retained.");
      };
      std::vector<std::string> entries{"all"};
      const auto* local = kpm::option_block(get_options(), "LDOS");
      if (local && local->find_option("atom_list"))
      {
        entries.clear();
        local->get_option("atom_list", entries);
      }
      else if (get_options().find_option("ldos_atom_list"))
      {
        entries.clear();
        get_options().get_option("ldos_atom_list", entries);
      }
      std::vector<bool> selected(atoms.size(), false);
      for (const auto& entry : entries)
      {
        if (entry == "all")
        {
          std::fill(selected.begin(), selected.end(), true);
          continue;
        }
        if (!entry.empty() && std::isdigit(static_cast<unsigned char>(entry.front())))
        {
          const auto colon = entry.find(':');
          const auto parse = [](const std::string& value)
          {
            if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
              throw std::invalid_argument("atom index");
            std::size_t end = 0;
            const auto result = std::stoull(value, &end);
            if (end != value.size()) throw std::invalid_argument("atom index");
            return result;
          };
          try
          {
            const auto first = parse(entry.substr(0, colon));
            const auto last = colon == std::string::npos ? first : parse(entry.substr(colon + 1));
            if (first == 0 || last > atoms.size() || last < first) warn(entry);
            if (last >= first)
              for (auto index = std::max(1ull, first); index <= std::min<unsigned long long>(atoms.size(), last); ++index)
                selected[static_cast<std::size_t>(index - 1)] = true;
          }
          catch (const std::exception&) { warn(entry); }
        }
        else
        {
          bool found = false;
          for (std::size_t i = 0; i < atoms.size(); ++i)
            if (atoms[i].get_specie().get_string() == entry)
            {
              selected[i] = true;
              found = true;
            }
          if (!found) warn(entry);
        }
      }
      _ldos_atoms.clear();
      _ldos_atoms.reserve(std::count(selected.begin(), selected.end(), true));
      for (std::size_t i = 0; i < selected.size(); ++i)
        if (selected[i]) _ldos_atoms.push_back(i);
      if (_ldos_atoms.empty())
      {
        if (root) Messages::info("WARNING: KPM LDOS skipped: ldos_atom_list contains no existing atoms.");
        _compute_ldos = false;
        _use_tetrahedra = _compute_dos && _use_tetrahedra;
      }
      else
      {
        prepare_local_groups();
        Messages::info("KPM local observables: " + std::to_string(_ldos_atoms.size()) +
            " selected atoms; exact local orbital probes; no LDOS cache.");
        Messages::info(_gmp_sampling ? "KPM LDOS: GMP uses no spatial symmetry reduction of atomic projections." :
            "KPM LDOS: full periodic k-cell with the requested number_of_elements (atomic labels are not symmetry averaged).");
      }

    }
    catch (const std::exception& error) { failure = error.what(); }
  }
  comm.broadcast(failure);
  if (!failure.empty()) throw SolveFailedException(failure);
  comm.broadcast(_ldos_atoms);
  int enabled = _compute_ldos;
  comm.broadcast(enabled);
  _compute_ldos = enabled;
  if (!_compute_ldos) _use_tetrahedra = _compute_dos && _use_tetrahedra;
}

void
Kpm::solve_ldos(const std::vector<KPoint>& points, const std::vector<Tetrahedron>& tetrahedra,
    const MomentCache& samples, const std::vector<double>& energies, double& moment_seconds,
    double& output_seconds)
{
  // LDOS owns its prepared operator on the calling thread, not the prefetch
  // worker. Release that worker's idle VRAM before allocating LDOS vectors.
  if (_hamiltonian->get_communicator().rank() == 0) _gpu_worker.reset();
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = comm.rank() == 0;
  const std::vector<Atom> no_atoms;
  const auto& atoms = root ? _hamiltonian->get_atomistic_structure()->get_structure_atoms() : no_atoms;
  const bool use_tetrahedra = _use_tetrahedra && local_spectra();
  const auto count = _ldos_atoms.size();
  const double weight_sum = std::accumulate(points.begin(), points.end(), 0.0,
      [](double sum,const KPoint& k) { return sum+k.weight; });
  if (!(weight_sum > 0) || !std::isfinite(weight_sum) ||
      std::any_of(points.begin(),points.end(),[](const KPoint& k){return !std::isfinite(k.weight) || k.weight<0;}))
    throw SolveFailedException("Invalid local-observable k weights.");
  double max_sigma = 0.0;
  const auto bins = energies.size() > 0 ? energies.size() - 1 : 0;
  const auto directory = get_output_directory();
  const auto root_operation = [&](const auto& operation)
  {
    std::string failure;
    if (root)
    {
      const auto began = KpmClock::now();
      const double prior_moments = moment_seconds;
      try { operation(); }
      catch (const std::exception& error) { failure = error.what(); }
      output_seconds += std::max(0.0, elapsed_seconds(began) - (moment_seconds - prior_moments));
    }
    comm.broadcast(failure);
    if (!failure.empty()) throw SolveFailedException(failure);
  };
  struct Vertex { std::vector<double> knots, edges; };
  std::vector<Vertex> vertices;
  std::vector<GapInterval> gaps;
  std::vector<std::vector<std::pair<std::size_t, std::size_t>>> incident;
  std::vector<std::array<std::size_t, 4>> vertex_ids;
  std::unique_ptr<kpm::LdosBuffer> jackson, tetrahedron, population, greens;
  int quantiles = 0, intervals = 0;
  std::size_t ranks = 0;
  double volume = 0.0;
  root_operation([&]
  {
    if (local_spectra()) jackson = std::make_unique<kpm::LdosBuffer>(directory, bins, count);
    if (population_outputs())
      population = std::make_unique<kpm::LdosBuffer>(directory, _occupation_points.size(), count, "atomic population");
    if (_plot_local_greens)
      greens = std::make_unique<kpm::LdosBuffer>(directory, 3*energies.size(), count, "local Green function");
    if (!use_tetrahedra) return;
    tetrahedron = std::make_unique<kpm::LdosBuffer>(directory, bins, count);
    gaps = find_tetrahedron_gaps(points, samples);
    std::vector<double> lo, hi;
    for (const auto& gap : gaps) { lo.push_back(gap.lower); hi.push_back(gap.upper); }
    intervals = static_cast<int>(gaps.size()) + 1;
    quantiles = _tetrahedron_quantiles > 0 ? _tetrahedron_quantiles :
        static_cast<int>(std::clamp(4.0 * samples.at(points.front().cartesian)->moments.front(), 128.0, 1024.0));
    ranks = static_cast<std::size_t>(quantiles) * intervals;
    if (ranks > static_cast<std::size_t>(std::numeric_limits<int>::max()) - intervals ||
        ranks + intervals > static_cast<std::size_t>(std::numeric_limits<int>::max()) - energies.size())
      throw SolveFailedException("Too many KPM LDOS spectral quantiles.");
    vertices.resize(points.size());
    incident.resize(points.size());
    std::map<libMesh::Point, std::size_t> ids;
    for (std::size_t k = 0; k < points.size(); ++k) ids.emplace(points[k].cartesian, k);
    const double unused = 0.0;
    parallel_jobs(points.size(), worker_count(points.size()), [&](std::size_t k, int)
    {
      const auto& sample = *samples.at(points[k].cartesian);
      auto& vertex = vertices[k];
      vertex.knots.resize(ranks);
      vertex.edges.resize(ranks + intervals);
      std::vector<double> masses(intervals);
      int status = kpm_spectral_quantiles(_num_moments, sample.moments.data(), sample.center,
          sample.half_width, quantiles, intervals - 1, lo.empty() ? &unused : lo.data(),
          hi.empty() ? &unused : hi.data(), vertex.knots.data(), masses.data());
      if (!status) status = kpm_spectral_partition(_num_moments, sample.moments.data(), sample.center,
          sample.half_width, quantiles, intervals - 1, lo.empty() ? &unused : lo.data(),
          hi.empty() ? &unused : hi.data(), vertex.edges.data());
      if (status) throw SolveFailedException(kpm_error(status));
      // Outer edges must include the complete LOCAL spectrum, even if its
      // safe rescaling differs from the stochastic total-trace rescaling.
      vertex.edges.front() = -std::numeric_limits<double>::infinity();
      vertex.edges.back() = std::numeric_limits<double>::infinity();
    });
    for (std::size_t t = 0; t < tetrahedra.size(); ++t)
    {
      std::array<std::size_t, 4> corners;
      for (std::size_t v = 0; v < 4; ++v)
      {
        corners[v] = ids.at(tetrahedra[t].vertices[v]);
        incident[corners[v]].emplace_back(t, v);
      }
      vertex_ids.push_back(corners);
      volume += tetrahedra[t].volume;
    }
    if (!(volume > 0.0) || !std::isfinite(volume))
      throw SolveFailedException("Invalid KPM LDOS tetrahedron volume.");
    Messages::info("KPM LDOS tetrahedron: shared total-spectrum quantiles and gap splits; atom-projected interval masses.");
  });

  for (std::size_t k = 0; k < points.size(); ++k)
  {
    std::vector<int> rows, columns;
    std::vector<libMesh::Complex> values;
    const int dimension = assemble_csr(points[k].cartesian, rows, columns, values);
    root_operation([&]
    {
      if (static_cast<std::size_t>(dimension) < atoms.size() || dimension % atoms.size() != 0)
        throw SolveFailedException("KPM LDOS requires an identical consecutive spin-orbital basis on each ETB atom.");
      const int orbitals = dimension / atoms.size();
      if (_plot_charge)
        for (auto index : _ldos_atoms)
          if (_charge_reference.at(atoms[index].get_specie().get_string()) > orbitals)
            throw SolveFailedException("Charge reference exceeds the represented orbital count; supply basis electron counts, not nuclear charges.");
      const int nonzeros = prepare_csr(dimension, rows, columns, values);
      kpm::progress("KPM LDOS " + k_point_header(points[k].scaled, k + 1, points.size()));
      // Build the unit-mass tetrahedron response once per k, then reuse it for
      // every atom. Linearity avoids storing atoms x k-points x moments/weights.
      std::unique_ptr<kpm::LdosBuffer> response;
      std::vector<std::pair<std::size_t, std::size_t>> response_span(ranks, {bins, 0});
      if (use_tetrahedra)
      {
        response = std::make_unique<kpm::LdosBuffer>(directory, ranks, bins);
        std::vector<double> idos(energies.size()), tail(energies.size());
        for (std::size_t q = 0; q < ranks; ++q)
        {
          std::fill(idos.begin(), idos.end(), 0.0);
          std::fill(tail.begin(), tail.end(), 0.0);
          for (const auto& entry : incident[k])
          {
            const auto t = entry.first;
            std::array<double, 5> knots;
            for (std::size_t v = 0; v < 4; ++v) knots[v] = vertices[vertex_ids[t][v]].knots[q];
            knots[4] = knots[entry.second];
            std::sort(knots.begin(), knots.end());
            const double weight = 0.25 * tetrahedra[t].volume / volume;
            const auto begin = std::lower_bound(energies.begin(), energies.end(), knots.front());
            const auto end = std::lower_bound(begin, energies.end(), knots.back());
            if (begin != end) kpm_add_projected_tetrahedron_idos(knots.data(), weight, end - begin,
                energies.data() + (begin - energies.begin()), idos.data() + (begin - energies.begin()));
            if (end != energies.end()) tail[end - energies.begin()] += weight;
          }
          double cumulative = 0.0;
          for (std::size_t e = 0; e < energies.size(); ++e)
          {
            cumulative += tail[e];
            idos[e] += cumulative;
            if (e)
            {
              const double value = std::max(0.0, idos[e] - idos[e - 1]) / (energies[e] - energies[e - 1]);
              (*response)[q * bins + e - 1] = value;
              if (value > 0.0)
              {
                response_span[q].first = std::min(response_span[q].first, e - 1);
                response_span[q].second = e;
              }
            }
          }
        }
      }
      // Bound the moment matrix independently of atom count; recurrence vectors
      // already have bounded CPU/GPU workspaces in the core. Assemble H(k)
      // once for all LDOS batches (a prior total-trace pass may also need H).
      const auto batch_limit = std::min<std::size_t>(64, std::max<std::size_t>(1,
          (16u * 1024u * 1024u) / sizeof(double) / _num_moments));
      std::vector<int> work_rows, work_columns, starts;
      std::vector<libMesh::Complex> work_values;
      std::vector<double> moments;
      std::vector<std::int64_t> seeds;
      std::vector<double> queries = energies;
      if (use_tetrahedra) queries.insert(queries.end(), vertices[k].edges.begin(), vertices[k].edges.end());
      const int max_workers = worker_count(std::min(batch_limit, count));
      std::vector<std::vector<double>> local_idos(max_workers, std::vector<double>(queries.size()));
      // Own one compacted/scaled operator for this K, including GPU residency.
      // Scope cleanup also runs if recurrence or reconstruction throws.
      work_rows = std::move(rows);
      work_columns = std::move(columns);
      work_values = std::move(values);
      struct OperatorScope { ~OperatorScope() { kpm_release_operator(); } } operator_scope;
      double functional_center = std::numeric_limits<double>::quiet_NaN(), functional_half = 0;
      std::vector<kpm::MomentFunctionals> functionals;
      for (std::size_t first = 0; first < count; first += batch_limit)
      {
        kpm::PhaseTimer preparation(kpm::Prepare);
        const auto width = std::min(batch_limit, count - first);
        if (width > static_cast<std::size_t>(std::numeric_limits<int>::max() / orbitals))
          throw SolveFailedException("KPM LDOS batch probe count exceeds the supported range.");
        starts.resize(width);
        seeds.assign(width, _seed);
        for (std::size_t a = 0; a < width; ++a) starts[a] = _ldos_atoms[first + a] * orbitals + 1;
        moments.resize(width * _num_moments);
        libMesh::Complex unused_value{};
        int unused_column = 1, no_color = 0;
        double center, half_width;
        std::array<char, 256> error{};
        preparation.stop();
        const auto started = KpmClock::now();
        const int status = kpm_compute_moments(dimension, nonzeros, work_rows.data(),
            nonzeros ? work_columns.data() : &unused_column, nonzeros ? work_values.data() : &unused_value,
            _num_moments, orbitals, width, seeds.data(), _seed, &center, &half_width, moments.data(),
            _use_gpu, static_cast<int>(_cpu_parallel), error.data(), error.size(), -1, starts.data(),
            &unused_value, orbitals, orbitals, _lanczos_steps, 1, &no_color, _use_bsr ? orbitals : 1, first == 0 ? 1 : 2, _gpu_devices, 0.0, 0.0);
        moment_seconds += elapsed_seconds(started);
        if (status) throw SolveFailedException(error.front() ? error.data() : kpm_error(status));
        kpm::PhaseTimer reconstruction(kpm::Reconstruction);
        max_sigma = std::max(max_sigma, kpm::occupation_detail::pi*half_width/_num_moments);
        if (population_outputs())
        {
          if (center != functional_center || half_width != functional_half)
          {
            functionals = kpm::moment_functionals(_num_moments, center, half_width, _occupation_points, false);
            functional_center = center; functional_half = half_width;
          }
          // Disjoint atom columns: each worker writes its own cells.
          parallel_jobs(width, worker_count(width), [&](std::size_t a, int)
          {
            const auto* local = moments.data() + a*_num_moments;
            for (std::size_t q=0; q<functionals.size(); ++q)
            {
              const auto value = functionals[q].population(local);
              const double tolerance = 1e-8*std::max(1.0, local[0]);
              if (value < -tolerance || value > local[0]+tolerance)
                throw SolveFailedException("Atomic population violates its orbital state count.");
              (*population)[q*count+first+a] += (points[k].weight/weight_sum)*
                  std::clamp(value,0.0,local[0]);
            }
          });
        }
        if (_plot_local_greens)
          accumulate_local_greens(energies, moments.data(), width, first, center, half_width,
              points[k].weight/weight_sum, *greens);
        if (!local_spectra()) continue;
        const int workers = worker_count(width);
        parallel_jobs(width, workers, [&](std::size_t a, int worker)
        {
          auto& idos = local_idos[worker];
          const int status = kpm_sample_idos(_num_moments, moments.data() + a * _num_moments,
              center, half_width, queries.size(), queries.data(), idos.data());
          if (status) throw SolveFailedException(kpm_error(status));
          for (std::size_t e = 0; e < bins; ++e)
          {
            const double mass = idos[e + 1] - idos[e];
            (*jackson)[e * count + first + a] += points[k].weight *
                std::max(0.0, mass) / (energies[e + 1] - energies[e]);
          }
          if (use_tetrahedra)
            for (int interval = 0; interval < intervals; ++interval)
              for (int q = 0; q < quantiles; ++q)
              {
                const auto edge = energies.size() + static_cast<std::size_t>(interval) * (quantiles + 1) + q;
                const double difference = idos[edge + 1] - idos[edge];
                const double mass = std::max(0.0, difference);
                const auto rank = static_cast<std::size_t>(interval) * quantiles + q;
                if (mass != 0.0)
                {
                  // Avoid atom x quantile x full-window work when the
                  // tetrahedron response occupies only a few energy bins.
                  for (auto e = response_span[rank].first; e < response_span[rank].second; ++e)
                    (*tetrahedron)[e * count + first + a] += mass * (*response)[rank * bins + e];
                }
              }
        });
      }
    });
  }
  root_operation([&]
  {
    kpm::PhaseTimer reconstruction(kpm::Reconstruction);
    write_local_observables(energies, jackson.get(), tetrahedron.get(), population.get(), greens.get(), max_sigma);
    if (!_plot_ldos) return;
    const auto filename = directory + "/kpm_ldos.dat";
    std::ofstream output(filename);
    if (!output) throw SolveFailedException("Cannot write " + filename);
    output << std::setprecision(16) << "# KPM_LDOS 1\n"
        << "# LDOS integration k_points " << points.size() << "; independent DOS quadrature\n"
        << "# E: bin midpoint (eV); LDOS: states/eV/atom (all spin-orbitals)\n"
        << "# J = Jackson; T = tetrahedron; atom indices are 1-based original structure indices\n"
        << "# Coordinates: angstrom; atom records: index element x y z\n";
    for (const auto index : _ldos_atoms)
    {
      const auto& atom = atoms[index];
      const auto& position = atom.get_position();
      output << "# atom: " << index + 1 << ' ' << atom.get_specie().get_string();
      for (int axis = 0; axis < 3; ++axis) output << ' ' << position(axis);
      output << '\n';
    }
    output << "# columns: E_eV";
    for (const auto* method : (use_tetrahedra ? std::vector<const char*>{"J", "T"} : std::vector<const char*>{"J"}))
      for (const auto index : _ldos_atoms)
        output << ' ' << atoms[index].get_specie().get_string() << index + 1 << '(' << method << ')';
    output << '\n';
    // Match the standard TestSuite column-header convention. Keep the
    // preceding columns marker for LDOS viewers.
    output << "# E_eV";
    for (const auto* method : (use_tetrahedra ? std::vector<const char*>{"J", "T"} : std::vector<const char*>{"J"}))
      for (const auto index : _ldos_atoms)
        output << ' ' << atoms[index].get_specie().get_string() << index + 1 << '_' << method;
    output << '\n';
    for (std::size_t e = 0; e < bins; ++e)
    {
      output << 0.5 * (energies[e] + energies[e + 1]);
      for (std::size_t a = 0; a < count; ++a)
      {
        const double value = (*jackson)[e * count + a];
        output << ' ' << value;
      }
      if (use_tetrahedra)
        for (std::size_t a = 0; a < count; ++a)
        {
          const double value = (*tetrahedron)[e * count + a];
          output << ' ' << value;
        }
      output << '\n';
    }
    output.close();
    if (!output) throw SolveFailedException("Failed writing " + filename);

    const auto script_name = directory + "/kpm_ldos.spt";
    std::ofstream viewer(script_name);
    if (!viewer) throw SolveFailedException("Cannot write " + script_name);
    viewer << "# Run from the output directory: jmol -s kpm_ldos.spt\n"
        << "# Custom property syntax: https://chemapps.stolaf.edu/jmol/docs/#data\n"
        << "var ldosEnergy = 0.0; # eV: choose the nearest output bin\n"
        << "var ldosMethod = \"J\"; # J or T\n"
        << "var ldosHasT = " << (use_tetrahedra ? "true" : "false") << ";\n"
        << R"Jmol(var ldosLines = load("kpm_ldos.dat").split("\n");
var ldosXYZ = "";
var ldosIDs = [];
var ldosRow = [];
var ldosDistance = 1.0e300;
for (var ldosLine in ldosLines) {
  var fields = ldosLine.trim().split(" ");
  if (ldosLine.trim().length == 0) { continue; }
  if (fields[1] == "#") {
    if (fields.length == 7 && fields[2] == "atom:") {
      ldosIDs.push(fields[3] * 1.0);
      ldosXYZ += fields[4] + " " + fields[5] + " " + fields[6] + " " + fields[7] + "\n";
    }
  } else {
    var distance = abs(fields[1] - ldosEnergy);
    if (distance < ldosDistance) {
      ldosDistance = distance;
      ldosRow = fields;
    }
  }
}
if (ldosIDs.length == 0 || ldosRow.length < 2) { print "No LDOS data"; exit; }
if (ldosMethod != "J" && ldosMethod != "T") { print "Use method J or T"; exit; }
if (ldosMethod == "T" && !ldosHasT) { print "No tetrahedron LDOS in this file"; exit; }
var ldosN = ldosIDs.length;
var ldosGeometry = "" + ldosN + "\nKPM selected atoms\n" + ldosXYZ;
load inline @ldosGeometry;
var ldosValues = [];
var ldosOffset = 1;
if (ldosMethod == "T") { ldosOffset += ldosN; }
for (var i = 1; i <= ldosN; i++) { ldosValues.push(ldosRow[i + ldosOffset] * 1.0); }
{*}.property_ldos = ldosValues;
{*}.property_original_index = ldosIDs;
select *;
wireframe off;
spacefill 30%;
color atoms property_ldos;
hover "%e%[property_original_index]: LDOS = %[property_ldos] states/eV/atom";
print "LDOS: E = " + ldosRow[1] + " eV, method = " + ldosMethod;
)Jmol";
    viewer.close();
    if (!viewer) throw SolveFailedException("Failed writing " + script_name);
    Messages::info("KPM LDOS written to " + filename + "; Jmol script: " + script_name);

  });
}
