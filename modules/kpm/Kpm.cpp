/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#include <cstdint>

#include "Kpm.h"

#include "tibercad/atomistic/AtomisticStructure.h"
#include "tibercad/base/Device.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SolveFailedException.h"
#include "tibercad/io/Messages.h"
#include "tibercad/kintegration/KspaceIntegration.h"
#include "tibercad/module/SimulationEnvironment.h"
#include "tibercad/module/TiberModule.h"
#include "tibercad/physics/schroedinger/EigenvalueProblem.h"

#include "libmesh/mesh_base.h"
#include "libmesh/parallel.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

#include <fcntl.h>
#include <unistd.h>

extern "C" {
  void kpm_flush_fortran_output();

  int kpm_compute_moments(int n, int nnz, const int* row_ptr, const int* column,
      const libMesh::Complex* values, int num_moments, int num_probes,
      std::int64_t* seed, double* center, double* half_width, double* moments);

  int kpm_reconstruct_dos(int num_moments, const double* moments, double center,
      double half_width, int num_energies, const double* energies, double* dos, double* idos);
}

namespace
{
  // Assembly calls can write directly to stdout from C++ and Fortran.
  class QuietHamiltonianOutput
  {
    public:
      QuietHamiltonianOutput()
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
        const int fd = ::open(sink, O_WRONLY);
        const bool redirected = fd >= 0 && redirect(fd);
        if (fd >= 0)
          ::close(fd);
        if (!redirected)
        {
          ::close(_stdout);
          _stdout = -1;
          return;
        }
      }

      ~QuietHamiltonianOutput()
      {
        if (_stdout < 0)
          return;

        flush();
        if (!redirect(_stdout))
          std::perror("KPM: restoring stdout");
        ::close(_stdout);
      }

      QuietHamiltonianOutput(const QuietHamiltonianOutput&) = delete;
      QuietHamiltonianOutput& operator=(const QuietHamiltonianOutput&) = delete;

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
  };

  struct SpectrumMoments
  {
    double center;
    double half_width;
    double weight;
    std::vector<double> moments;
  };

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

  const char* kpm_error(int status)
  {
    switch (status)
    {
      case 1: return "the Hamiltonian contains invalid entries or has unusable spectral bounds";
      case 2: return "unable to allocate Fortran work arrays";
      default: return "non-finite result in the Chebyshev expansion or reconstruction";
    }
  }
}

Kpm::Kpm(const ModelOptions& options)
  : SimulationInterface(options)
{
  is_task(true);
  has_solution_vector(false);
}

void
Kpm::do_init()
{
  const auto provider = get_option("hamiltonian", std::string());
  if (provider.empty())
    throw InitFailedException("KPM requires 'hamiltonian' to name a simulation.");

  _hamiltonian = dynamic_cast<EigenvalueProblem*>(find_simulation(provider));
  if (_hamiltonian == nullptr)
    throw InitFailedException("KPM could not find Hamiltonian provider '" + provider + "'.");
  if (!_hamiltonian->is_initialized())
    _hamiltonian->init();

  _num_moments = get_option("num_moments", _num_moments);
  _num_probes = get_option("num_random_vectors", _num_probes);
  _num_energies = get_option("num_energy_points", _num_energies);
  _seed = get_option("seed", _seed);
  if (_num_moments < 2 || _num_probes < 1 || _num_energies < 2)
    throw InitFailedException("KPM requires at least two moments, one random vector and two energy points.");
  if (_seed <= 0)
    throw InitFailedException("KPM seed must be a positive integer.");

  if (get_options().find_option("energy_min") || get_options().find_option("energy_max"))
    throw InitFailedException("Use KPM energy_window = (E_min, E_max) for the energy limits.");
  if (get_options().find_option("k_points_file"))
    throw InitFailedException("KPM builds its k-grid automatically. Set k_grid_density to change its density.");

  _custom_energy_range = get_options().find_option("energy_window");
  if (_custom_energy_range)
  {
    std::vector<double> window;
    get_options().get_option("energy_window", window);
    if (window.size() != 2 || !std::isfinite(window[0]) || !std::isfinite(window[1]) ||
        window[0] >= window[1])
      throw InitFailedException("KPM energy_window must contain two finite, increasing limits in eV.");
    _energy_min = window[0];
    _energy_max = window[1];
  }

  _atomistic_name = get_option("atomistic_structure", std::string());
  if (get_options().find_option("k_grid_density"))
  {
    const auto value = get_option("k_grid_density", std::string());
    const auto* end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, _k_grid_density);
    if (parsed.ec != std::errc{} || parsed.ptr != end || _k_grid_density < 1)
      throw InitFailedException("KPM k_grid_density must be a positive integer.");
  }
}

std::vector<Kpm::KPoint>
Kpm::build_k_grid()
{
  ModelOptions options;
  const auto* provider_structure = _hamiltonian->get_atomistic_structure();
  const auto* structure = provider_structure;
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

  if (_hamiltonian->has_environment() && structure == provider_structure)
    options = _hamiltonian->parse_kspace_options(ModelOptions());

  unsigned int dimension = options.get_option("k_space_dimension", 0u);
  std::array<unsigned int, 3> periodic_axes{};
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

  libMesh::RealVectorValue line_direction;
  if (dimension == 1)
  {
    // The native 1D integration uses z. Rotate the line back to the periodic direction below.
    options.get_option("r1", line_direction);
    const double length = line_direction.norm();
    if (!std::isfinite(length) || length <= 0.0)
      throw SolveFailedException("KPM requires a nonzero lattice vector for 1D k-integration.");
    line_direction /= length;
    options.set_option("r1", libMesh::RealVectorValue(0.0, 0.0, length));
  }

  options.set_option("k_space_dimension", dimension);
  options.set_option("number_of_elements", std::vector<unsigned int>{static_cast<unsigned int>(_k_grid_density)});
  // Sample the mesh vertices, including Gamma, with their quadrature weights.
  options.set_option("quadrature_rule", "trapezoidal");
  options.set_option("quadrature_order", "first");

  auto& comm = _hamiltonian->get_communicator();
  libMesh::Parallel::Communicator serial_comm;
  comm.split(comm.rank(), 0, serial_comm);

  using Callback = KspaceIntegrationTemplate<Kpm>::Callback;
  const std::unique_ptr<KspaceIntegration> integration(
      KspaceIntegration::create(this, Callback{}, options, serial_comm));

  // Build the mesh once and share the ordered quadrature with every assembly rank.
  const bool root = (comm.rank() == 0);
  std::map<libMesh::Point, double> local_quadrature;
  std::string failure;
  if (root)
  {
    try
    {
      integration->init();
      const auto* mesh = integration->get_k_space()->get_k_mesh();
      if (dimension != 0 && mesh->n_active_elem() == 0)
        throw SolveFailedException("TiberCAD k-space integration could not build a reduced mesh for this cell.");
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
    const libMesh::Point point(coordinates[0], coordinates[1], coordinates[2]);
    libMesh::Point scaled;
    if (root)
    {
      scaled = point;
      integration->get_k_space()->inverse_transform(scaled);
      if (structure != nullptr && dimension < 3)
      {
        // Kspace stores the active reciprocal coordinates in its last components.
        libMesh::Point fractional;
        for (unsigned int i = 0; i < dimension; ++i)
          fractional(periodic_axes[i]) = scaled(3 - dimension + i);
        scaled = fractional;
      }
    }

    libMesh::Point cartesian(point);
    if (dimension == 1)
      for (unsigned int axis = 0; axis < 3; ++axis)
        cartesian(axis) = point(2) * line_direction(axis);
    points.push_back({cartesian, scaled, weight});
    total_weight += weight;
  }
  if (!std::isfinite(total_weight) || total_weight <= 0.0)
    throw SolveFailedException("KPM could not compute a positive volume for the k-grid.");

  for (auto& sample : points)
    sample.weight /= total_weight;
  return points;
}

void
Kpm::do_solve()
{
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = (comm.rank() == 0);
  const auto k_points = build_k_grid();
  std::vector<SpectrumMoments> spectra;
  std::int64_t seed = _seed;

  if (root)
    Messages::info("KPM k-points: " + std::to_string(k_points.size()));

  for (std::size_t index = 0; index < k_points.size(); ++index)
  {
    const auto& k = k_points[index];
    if (root)
    {
      std::ostringstream header;
      header << "Processing k-point (" << k.scaled(0) << ", "
             << k.scaled(1) << ", " << k.scaled(2) << ") ("
             << index + 1 << "/" << k_points.size() << ")";
      Messages::info(header.str());
    }

    int dimension;
    std::vector<libMesh::Complex> values;
    std::vector<int> columns;
    std::vector<int> rows;
    {
      QuietHamiltonianOutput quiet;
      _hamiltonian->set_k_point(k.cartesian);
      _hamiltonian->reinit();
      _hamiltonian->assemble();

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

    std::string failure;
    if (root)
    {
      try
      {
        const int nonzeros = prepare_csr(dimension, rows, columns, values);
        // Give Fortran valid addresses also for an empty sparse matrix.
        const libMesh::Complex unused_value{};
        const int unused_column = 1;
        spectra.push_back({0.0, 0.0, k.weight, std::vector<double>(_num_moments)});
        auto& sample = spectra.back();
        const int status = kpm_compute_moments(dimension, nonzeros, rows.data(),
            nonzeros ? columns.data() : &unused_column, nonzeros ? values.data() : &unused_value,
            _num_moments, _num_probes, &seed, &sample.center, &sample.half_width, sample.moments.data());
        if (status != 0)
          throw SolveFailedException(kpm_error(status));
      }
      catch (const std::exception& error)
      {
        failure = error.what();
      }
    }
    comm.broadcast(failure);
    if (!failure.empty())
      throw SolveFailedException(failure);
  }

  std::string failure;
  if (root)
  {
    try
    {
      double lower = _energy_min;
      double upper = _energy_max;
      if (!_custom_energy_range)
      {
        lower = std::numeric_limits<double>::infinity();
        upper = -lower;
        for (const auto& sample : spectra)
        {
          lower = std::min(lower, sample.center - sample.half_width);
          upper = std::max(upper, sample.center + sample.half_width);
        }
      }

      std::vector<double> energies(_num_energies);
      for (int i = 0; i < _num_energies; ++i)
      {
        const double fraction = double(i) / (_num_energies - 1);
        energies[i] = (1.0 - fraction) * lower + fraction * upper;
      }

      std::vector<double> dos_sum(_num_energies), idos_sum(_num_energies);
      std::vector<double> dos(_num_energies), idos(_num_energies);
      double smallest_width = std::numeric_limits<double>::infinity();
      double largest_width = 0.0;
      for (const auto& sample : spectra)
      {
        const int status = kpm_reconstruct_dos(_num_moments, sample.moments.data(),
            sample.center, sample.half_width, _num_energies, energies.data(), dos.data(), idos.data());
        if (status != 0)
          throw SolveFailedException(kpm_error(status));

        const double width = std::acos(-1.0) * (sample.half_width / _num_moments);
        smallest_width = std::min(smallest_width, width);
        largest_width = std::max(largest_width, width);
        for (int i = 0; i < _num_energies; ++i)
        {
          dos_sum[i] += sample.weight * dos[i];
          idos_sum[i] += sample.weight * idos[i];
        }
      }

      const auto filename = get_output_directory() + "/kpm_dos.dat";
      std::ofstream output(filename);
      if (!output)
        throw SolveFailedException("Cannot open '" + filename + "' for writing.");
      output << std::setprecision(16)
             << "# Chebyshev KPM with Jackson damping\n"
             << "# moments " << _num_moments << " probes " << _num_probes << " seed " << _seed
             << " k_points " << k_points.size() << '\n'
             << "# Approximate central Jackson widths over k-points (eV) "
             << smallest_width << ' ' << largest_width << '\n'
             << "# Energy (eV)   DOS (states/eV)   IDOS (states)\n";
      for (int i = 0; i < _num_energies; ++i)
        output << energies[i] << ' ' << dos_sum[i] << ' ' << idos_sum[i] << '\n';
      output.close();
      if (!output)
        throw SolveFailedException("Cannot finish writing '" + filename + "'.");
    }
    catch (const std::exception& error)
    {
      failure = error.what();
    }
  }
  comm.broadcast(failure);
  if (!failure.empty())
    throw SolveFailedException(failure);
}
