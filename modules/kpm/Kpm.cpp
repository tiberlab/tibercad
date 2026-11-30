/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#include <cstdint>

#include "Kpm.h"

#include "tibercad/atomistic/AtomisticStructure.h"
#include "tibercad/atomistic/BulkCrystal.h"
#include "tibercad/base/Device.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SolveFailedException.h"
#include "tibercad/io/Messages.h"
#include "tibercad/kintegration/Kspace.h"
#include "tibercad/kintegration/KspaceIntegration.h"
#include "tibercad/module/SimulationEnvironment.h"
#include "tibercad/module/TiberModule.h"
#include "tibercad/physics/schroedinger/EigenvalueProblem.h"
#include "tibercad/utils/Utils.h"

#include "libmesh/mesh_base.h"
#include "libmesh/parallel.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <fcntl.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
  void kpm_flush_fortran_output();

  int kpm_check_cuda(char* error, int error_size);

  int kpm_compute_moments(int n, int nnz, int* row_ptr, int* column,
      libMesh::Complex* values, int num_moments, int num_probes,
      std::int64_t* seed, double* center, double* half_width, double* moments,
      int use_cuda, char* error, int error_size, int groups, const int* group,
      const libMesh::Complex* phase, double norm_squared, int lanczos_steps,
      int color_period, const int* color, int block_size);

  int kpm_reconstruct_dos(int num_moments, const double* moments, double center,
      double half_width, int num_energies, const double* energies, double* dos, double* idos);

  int kpm_sample_idos(int num_moments, const double* moments, double center, double half_width,
      int num_energies, const double* energies, double* idos);

  int kpm_spectral_quantiles(int num_moments, const double* moments, double center, double half_width,
      int num_quantiles, int num_gaps, const double* gap_energies, double* quantiles, double* masses);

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

      // Keep KPM progress visible while the native integrator logs its own points.
      void info(const std::string& message) const
      {
        if (_stdout >= 0)
        {
          flush();
          redirect(_stdout);
        }
        Messages::info(message);
        if (_stdout >= 0)
        {
          flush();
          redirect(_sink);
        }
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
  for (const auto& plot : plots)
  {
    if (plot == "dos")
      _plot_dos = true;
    else if (plot == "spectral_function")
      _plot_spectral_function = true;
    else
      throw InitFailedException("Unknown KPM plot '" + plot + "'. Use dos or spectral_function.");
  }
}

void
Kpm::do_init()
{
  const auto backend = get_option("backend", std::string("cpu"));
  if (backend != "cpu" && backend != "gpu")
    throw InitFailedException("KPM backend must be 'cpu' or 'gpu'.");
  _use_gpu = (backend == "gpu");

  const auto sparse_format = get_option("gpu_sparse_format", std::string("csr"));
  if (sparse_format != "csr" && sparse_format != "bsr")
    throw InitFailedException("KPM gpu_sparse_format must be 'csr' or 'bsr'.");
  _use_bsr = (sparse_format == "bsr");
  if (_use_bsr && !_use_gpu)
    throw InitFailedException("KPM gpu_sparse_format = bsr requires backend = gpu.");

  const auto bounds = get_option("spectral_bounds", std::string("gershgorin"));
  if (bounds != "gershgorin" && bounds != "lanczos")
    throw InitFailedException("KPM spectral_bounds must be 'gershgorin' or 'lanczos'.");
  _lanczos_steps = 0;
  if (bounds == "lanczos")
  {
    _lanczos_steps = get_option("lanczos_steps", 32);
    if (_lanczos_steps < 2)
      throw InitFailedException("KPM lanczos_steps must be at least two.");
  }

  const auto probes = get_option("probe_mode", std::string("random"));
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
    throw InitFailedException("KPM builds its k-grid automatically. Set number_of_elements to change its density.");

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

  if (_plot_spectral_function && !get_options().has_submodel("Dispersion"))
    throw InitFailedException("KPM spectral_function requires a Dispersion block with a k-path.");

  // Accept the previous keyword as an opt-in for existing input files.
  _use_tetrahedra = _plot_dos &&
      get_option("tetrahedron", get_options().find_option("tetrahedron_window"));
  if (_use_tetrahedra)
  {

    _custom_tetrahedron_gap = get_options().find_option("tetrahedron_gap_energy");
    if (_custom_tetrahedron_gap)
    {
      _tetrahedron_gap_energy = get_option("tetrahedron_gap_energy", 0.0);
      if (!std::isfinite(_tetrahedron_gap_energy))
        throw InitFailedException("KPM tetrahedron_gap_energy must be finite.");
    }
    if (get_options().find_option("tetrahedron_quantiles"))
    {
      _tetrahedron_quantiles = get_option("tetrahedron_quantiles", 0);
      if (_tetrahedron_quantiles < 2)
        throw InitFailedException("KPM tetrahedron_quantiles must be at least two.");
    }
  }

  _atomistic_name = get_option("atomistic_structure", std::string());
  if (get_options().find_option("k_grid_density"))
    throw InitFailedException("KPM: use number_of_elements in place of k_grid_density.");

  std::vector<int> divisions{4, 4, 4};
  get_options().get_option("number_of_elements", divisions);
  if (divisions.size() != 3 || std::any_of(divisions.begin(), divisions.end(),
      [](int count) { return count <= 0; }))
    throw InitFailedException("KPM number_of_elements requires three positive integers.");
  std::copy(divisions.begin(), divisions.end(), _number_of_elements.begin());
}

ModelOptions
Kpm::kspace_options(ModelOptions options, std::array<unsigned int, 3>& periodic_axes, bool& atomistic)
{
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
    options = _hamiltonian->parse_kspace_options(options);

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
Kpm::build_k_grid(std::vector<Tetrahedron>& tetrahedra)
{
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
  options.set_option("k_grid_mode", "wedge");
  options.set_option("k_mesh_tetrahedra", _use_tetrahedra);
  options.set_option("quadrature_type", "trapezoidal");
  options.set_option("quadrature_order", "first");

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
      if (_use_tetrahedra && dimension != 3)
        throw SolveFailedException("KPM tetrahedron integration requires a 3D k-space mesh.");
      if (dimension != 0)
      {
        if (mesh.n_active_elem() == 0)
          throw SolveFailedException("TiberCAD k-space integration could not build a mesh for this cell.");
        std::ostringstream summary;
        summary << "KPM irreducible k-wedge symmetry multiplicity: " << space->get_degeneracy_factor()
                << ", active elements: " << mesh.n_active_elem();
        Messages::info(summary.str());
      }

      if (_use_tetrahedra)
      {
        for (auto it = mesh.active_local_elements_begin(); it != mesh.active_local_elements_end(); ++it)
        {
          const auto& element = **it;
          if (element.type() != libMesh::TET4)
            throw SolveFailedException("KPM could not tetrahedralize the 3D k-space mesh.");
          const double volume = std::abs(element.volume());
          if (!(volume > 0.0) || !std::isfinite(volume))
            throw SolveFailedException("Invalid volume for a KPM k-space tetrahedron.");

          tetrahedra.push_back({{element.point(0), element.point(1),
              element.point(2), element.point(3)}, volume});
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
  std::vector<double> coordinates;
  std::string failure;
  double cells = 0.0;
  if (comm.rank() == 0)
  {
    try
    {
      const auto& dispersion = get_options().submodels_begin("Dispersion")->second;
      const auto path = dispersion.get_option("k_path", dispersion.get_option("k-path", std::string()));
      if (path.empty() || path.find('-') == std::string::npos || path.front() == '-' ||
          path.back() == '-' || path.find("--") != std::string::npos)
        throw SolveFailedException("KPM Dispersion requires a k-path such as G-X-L.");

      std::array<unsigned int, 3> periodic_axes{};
      bool atomistic = false;
      auto options = kspace_options(dispersion, periodic_axes, atomistic);
      if (options.get_option("k_space_dimension", 0u) == 0)
        throw SolveFailedException("KPM spectral_function requires a periodic direction.");

      // The supercell reciprocal basis is used to fold each reference-cell k.
      std::unique_ptr<Kspace> supercell;
      const auto reference = dispersion.get_option("unfold_to", std::string());
      if (dispersion.has_submodel("unfold_to"))
        throw SolveFailedException("Use KPM Dispersion unfold_to = region_name.");
      if (!reference.empty())
      {
        if (_hamiltonian->get_type() != "empirical_tb" || !atomistic ||
            _hamiltonian->get_atomistic_structure() == nullptr ||
            options.get_option("k_space_dimension", 0u) != 3 || !_hamiltonian->has_environment())
          throw SolveFailedException("KPM unfolding requires a 3D periodic empirical_tb Hamiltonian.");

        const auto& device = _hamiltonian->get_environment().get_device();
        const auto* material = device.get_material(reference);
        if (material == nullptr)
          throw SolveFailedException("KPM unfold_to could not find a material for region '" + reference + "'.");
        std::unique_ptr<BulkCrystal> bulk(BulkCrystal::create(material));
        if (!bulk)
          throw SolveFailedException("KPM could not create the unfolding reference crystal.");
        bulk->init();

        libMesh::RealVectorValue a, b, c;
        bulk->get_lattice_vectors(a, b, c);
        a *= 0.1;
        b *= 0.1;
        c *= 0.1;
        const double volume = a * b.cross(c);
        if (!std::isfinite(volume) || volume == 0.0)
          throw SolveFailedException("KPM unfolding reference has an invalid cell volume.");

        std::array<libMesh::RealVectorValue, 3> super_vectors;
        _hamiltonian->get_atomistic_structure()->get_lattice_vectors(
            super_vectors[0], super_vectors[1], super_vectors[2]);
        const std::array<libMesh::RealVectorValue, 3> dual{
          b.cross(c) / volume, c.cross(a) / volume, a.cross(b) / volume};
        for (auto& vector : super_vectors)
        {
          vector *= 0.1;
          for (const auto& axis : dual)
          {
            const double coefficient = vector * axis;
            if (!std::isfinite(coefficient) || std::abs(coefficient - std::round(coefficient)) > 1e-5)
              throw SolveFailedException("KPM unfolding requires commensurate supercell and reference lattices.");
          }
        }
        cells = std::round(std::abs((super_vectors[0] * super_vectors[1].cross(super_vectors[2])) / volume));
        if (!(cells >= 1.0) || !std::isfinite(cells))
          throw SolveFailedException("KPM unfolding could not determine the number of reference cells.");

        ModelOptions folding;
        folding.set_option("k_space_dimension", 3u);
        folding.set_option("number_of_nodes", 2);
        for (unsigned int i = 0; i < super_vectors.size(); ++i)
          folding.set_option("r" + std::to_string(i + 1), super_vectors[i]);
        supercell = std::make_unique<Kspace>(folding, serial_comm);

        options.set_option("r1", a);
        options.set_option("r2", b);
        options.set_option("r3", c);
      }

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
        auto folded = point;
        if (supercell)
        {
          supercell->inverse_transform(folded);
          for (unsigned int axis = 0; axis < 3; ++axis)
            folded(axis) -= std::round(folded(axis));
          supercell->transform_point(folded);
        }
        auto scaled = point;
        space.inverse_transform(scaled);
        for (const auto& k : {point, folded, scaled})
          for (unsigned int axis = 0; axis < 3; ++axis)
          {
            if (!std::isfinite(k(axis)))
              throw SolveFailedException("KPM Dispersion contains a non-finite k-point.");
            coordinates.push_back(k(axis));
          }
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
  path.reserve(coordinates.size() / 9);
  for (std::size_t i = 0; i < coordinates.size(); i += 9)
  {
    const libMesh::Point point(coordinates[i], coordinates[i + 1], coordinates[i + 2]);
    const double distance = path.empty() ? 0.0 :
        path.back().distance + (point - path.back().cartesian).norm();
    if (!std::isfinite(distance) || (!path.empty() && distance <= path.back().distance))
      throw SolveFailedException("KPM Dispersion requires distinct consecutive k-points.");
    const libMesh::Point folded(coordinates[i + 3], coordinates[i + 4], coordinates[i + 5]);
    const libMesh::Point scaled(coordinates[i + 6], coordinates[i + 7], coordinates[i + 8]);
    path.push_back({point, scaled, folded, distance, cells});
  }
  return path;
}

void
Kpm::compute_moments(const libMesh::Point& point, const libMesh::Point& folded, double cells,
    std::int64_t& seed, MomentCache& samples, double& moment_seconds)
{
  const auto& comm = _hamiltonian->get_communicator();
  const bool root = (comm.rank() == 0);
  int dimension;
  std::vector<libMesh::Complex> values;
  std::vector<int> columns;
  std::vector<int> rows;
  {
    QuietOutput quiet;
    _hamiltonian->set_k_point(folded);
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
      SpectrumMoments sample;
      const int nonzeros = prepare_csr(dimension, rows, columns, values);
      libMesh::Complex unused_value{};
      int unused_column = 1;
      sample.moments.resize(_num_moments);
      std::array<char, 256> error{};
      const auto start = KpmClock::now();
      std::vector<int> group;
      std::vector<libMesh::Complex> phase;
      int groups = 0;
      double norm_squared = dimension;
      if (cells > 0.0)
      {
        const auto* structure = _hamiltonian->get_atomistic_structure();
        const auto& atoms = structure->get_structure_atoms();
        if (atoms.empty() || atoms.size() != structure->get_N_without_H() ||
            static_cast<std::size_t>(dimension) < atoms.size() || dimension % atoms.size() != 0)
          throw SolveFailedException("KPM unfolding requires a uniform ETB orbital basis without passivation.");

        // ETB stores the spin-orbitals of each atom together. With a
        // common ordered basis, the row's offset identifies its spin-orbital.
        const auto orbitals_per_atom = dimension / atoms.size();
        std::map<Atom::label_t, std::pair<int, std::size_t>> sublattices;
        const double amplitude = 1.0 / std::sqrt(cells);
        group.reserve(dimension);
        phase.reserve(dimension);
        for (const auto& atom : atoms)
        {
          const auto [it, inserted] = sublattices.try_emplace(atom.get_label(), groups, 0);
          if (inserted)
            groups += orbitals_per_atom;
          ++it->second.second;
          const auto coefficient = std::polar(amplitude, 0.1 * (point * libMesh::Point(atom.get_position())));
          for (std::size_t orbital = 0; orbital < orbitals_per_atom; ++orbital)
          {
            group.push_back(it->second.first + orbital + 1);
            phase.push_back(coefficient);
          }
        }

        for (const auto& entry : sublattices)
          if (static_cast<double>(entry.second.second) != cells)
            throw SolveFailedException("KPM unfolding requires one site per sublattice label in the reference cell.");
        norm_squared = groups;
      }
      int color_period = 1;
      int num_probes = _num_probes;
      std::vector<int> color;
      if (_colored_probes && groups == 0)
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

      int block_size = 1;
      if (_use_bsr && _hamiltonian->get_type() == "empirical_tb")
      {
        const auto* structure = _hamiltonian->get_atomistic_structure();
        const auto atoms = structure ? structure->get_N_atoms() : 0u;
        if (atoms > 0 && dimension % atoms == 0)
          block_size = dimension / atoms;
      }
      const int no_group = 0;
      const int status = kpm_compute_moments(dimension, nonzeros, rows.data(),
          nonzeros ? columns.data() : &unused_column, nonzeros ? values.data() : &unused_value,
          _num_moments, num_probes, &seed, &sample.center, &sample.half_width,
          sample.moments.data(), _use_gpu, error.data(), error.size(), groups,
          groups ? group.data() : &no_group, groups ? phase.data() : &unused_value, norm_squared,
          _lanczos_steps, color_period, color_period > 1 ? color.data() : &no_group, block_size);
      moment_seconds += elapsed_seconds(start);
      if (status != 0)
        throw SolveFailedException(error.front() ? std::string(error.data()) : kpm_error(status));
      samples.emplace(point, std::move(sample));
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

void
Kpm::do_solve()
{
  if (!_plot_dos && !_plot_spectral_function)
    return;

  const auto& comm = _hamiltonian->get_communicator();
  const bool root = (comm.rank() == 0);
  if (_use_gpu)
  {
    std::string failure;
    if (root)
    {
      std::array<char, 256> error{};
      if (kpm_check_cuda(error.data(), error.size()) != 0)
        failure = error.front() ? error.data() : "KPM GPU backend requires a build with --with-cuda=DIR.";
    }
    comm.broadcast(failure);
    if (!failure.empty())
      throw SolveFailedException(failure);
  }

  const auto start = KpmClock::now();
  std::vector<Tetrahedron> tetrahedra;
  const auto grid = _plot_dos ? build_k_grid(tetrahedra) : std::vector<KPoint>();
  const auto path = _plot_spectral_function ? build_k_path() : std::vector<KPathPoint>();
  const double grid_seconds = elapsed_seconds(start);
  double moment_seconds = 0.0;
  double assembly_seconds = 0.0;
  double output_seconds = 0.0;

  if (root)
  {
    Messages::info(_use_gpu ? "KPM moment backend: CUDA" : "KPM moment backend: CPU");
#ifdef _OPENMP
    const std::string moment_workers = _use_gpu ? "" :
        "moments " + std::to_string(omp_get_max_threads()) + ", ";
    Messages::info("KPM OpenMP worker limits: " + moment_workers +
        "spectral reconstruction " + std::to_string(worker_count(std::max(grid.size(), path.size()))) +
        ", available logical CPUs " + std::to_string(omp_get_num_procs()));
#endif
  }

  const auto process = [&](const auto& points, const auto& write)
  {
    MomentCache samples;
    std::int64_t seed = _seed;
    const auto compute_start = KpmClock::now();
    const double prior_moments = moment_seconds;
    std::set<libMesh::Point> visited;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
      const auto& k = points[i];
      if (!visited.insert(k.cartesian).second)
        continue;
      if (root)
        Messages::info(k_point_header(k.scaled, i + 1, points.size()));
      if constexpr (std::is_same_v<std::decay_t<decltype(k)>, KPathPoint>)
        compute_moments(k.cartesian, k.folded, k.cells, seed, samples, moment_seconds);
      else
        compute_moments(k.cartesian, k.cartesian, 0.0, seed, samples, moment_seconds);
    }
    assembly_seconds += std::max(0.0, elapsed_seconds(compute_start) - (moment_seconds - prior_moments));

    std::string failure;
    if (root)
    {
      try
      {
        const auto output_start = KpmClock::now();
        write(samples, energy_grid(samples));
        output_seconds += elapsed_seconds(output_start);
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

  if (_plot_dos)
  {
    if (root)
      Messages::info("KPM DOS k-points: " + std::to_string(grid.size()));
    process(grid, [&](const auto& samples, const auto& energies)
    {
      write_dos(grid, tetrahedra, samples, energies);
    });
  }

  if (_plot_spectral_function)
  {
    if (root)
      Messages::info("KPM spectral function k-points: " + std::to_string(path.size()));
    process(path, [&](const auto& samples, const auto& energies)
    {
      write_spectral_function(path, samples, energies);
    });
  }

  if (root)
    Messages::info("KPM wall times (s): k sampling " + std::to_string(grid_seconds) +
        ", assembly/export " + std::to_string(assembly_seconds) +
        ", moments " + std::to_string(moment_seconds) +
        ", output " + std::to_string(output_seconds));
}

std::vector<double>
Kpm::energy_grid(const MomentCache& samples) const
{
  double lower = _energy_min;
  double upper = _energy_max;
  if (!_custom_energy_range)
  {
    lower = std::numeric_limits<double>::infinity();
    upper = -lower;
    for (const auto& entry : samples)
    {
      const auto& sample = entry.second;
      lower = std::min(lower, sample.center - sample.half_width);
      upper = std::max(upper, sample.center + sample.half_width);
    }
  }

  std::vector<double> energies(_num_energies);
  for (int i = 0; i < _num_energies; ++i)
  {
    const double fraction = double(i) / (_num_energies - 1);
    energies[i] = (1.0 - fraction) * lower + fraction * upper;
    if (!std::isfinite(energies[i]) || (i > 0 &&
        (!(energies[i] > energies[i - 1]) || !std::isfinite(energies[i] - energies[i - 1]))))
      throw SolveFailedException("KPM requires distinct, finite energy bins.");
  }
  return energies;
}

void
Kpm::write_dos(const std::vector<KPoint>& points, const std::vector<Tetrahedron>& tetrahedra,
    const MomentCache& samples, const std::vector<double>& energies)
{
  const int workers = worker_count(points.size());
  using EnergyVector = std::vector<double>;
  std::vector<EnergyVector> idos_partials(workers, EnergyVector(_num_energies));
  auto dos_work = idos_partials;
  auto idos_work = idos_partials;
  parallel_jobs(points.size(), workers, [&](std::size_t index, int worker)
  {
    const auto& k = points[index];
    const auto& sample = samples.at(k.cartesian);
    auto& dos = dos_work[worker];
    auto& idos = idos_work[worker];
    const int status = kpm_reconstruct_dos(_num_moments, sample.moments.data(),
        sample.center, sample.half_width, _num_energies, energies.data(), dos.data(), idos.data());
    if (status != 0)
      throw SolveFailedException(kpm_error(status));
    for (int i = 0; i < _num_energies; ++i)
      idos_partials[worker][i] += k.weight * idos[i];
  });

  std::vector<double> idos_sum(_num_energies);
  for (int worker = 0; worker < workers; ++worker)
    for (int i = 0; i < _num_energies; ++i)
      idos_sum[i] += idos_partials[worker][i];

  if (_use_tetrahedra)
  {
    const auto start = KpmClock::now();
    write_tetrahedron_dos(points, tetrahedra, samples, energies, idos_sum);
    Messages::info("KPM tetrahedron post-processing (s): " + std::to_string(elapsed_seconds(start)));
    return;
  }

  const auto filename = get_output_directory() + "/kpm_dos.dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << "# Chebyshev KPM with Jackson damping\n"
         << "# moments " << _num_moments << (_colored_probes ? " minimum_probes " : " probes ")
         << _num_probes << " seed " << _seed
         << " k_points " << points.size() << '\n'
         << "# Energy midpoint (eV)   Jackson DOS (states/eV)\n";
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
  const auto filename = get_output_directory() + "/kpm_A(k,E).dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << (path.front().cells > 0.0 ? "# Unfolded spectral function" : "# Spectral function")
         << " from Chebyshev KPM with Jackson damping\n"
         << "# k distance (nm^-1)   Energy (eV)   A(k,E) (states/eV)   kx   ky   kz (nm^-1)\n";

  // Reconstruct bounded batches in parallel and write them in path order.
  const int workers = worker_count(path.size());
  std::vector<std::vector<double>> dos(workers, std::vector<double>(_num_energies));
  auto idos = dos;
  for (std::size_t first = 0; first < path.size(); )
  {
    const auto count = std::min<std::size_t>(workers, path.size() - first);
    parallel_jobs(count, workers, [&](std::size_t i, int worker)
    {
      const auto& sample = samples.at(path[first + i].cartesian);
      const int status = kpm_reconstruct_dos(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, _num_energies, energies.data(), dos[i].data(), idos[worker].data());
      if (status != 0)
        throw SolveFailedException(kpm_error(status));
    });

    for (std::size_t i = 0; i < count; ++i)
    {
      const auto& point = path[first + i];
      for (int j = 0; j < _num_energies; ++j)
        output << point.distance << ' ' << energies[j] << ' ' << dos[i][j] << ' '
               << point.cartesian(0) << ' ' << point.cartesian(1) << ' ' << point.cartesian(2) << '\n';
      output << '\n';
    }
    first += count;
  }
  output.close();
  if (!output)
    throw SolveFailedException("Cannot finish writing '" + filename + "'.");
}

std::vector<double>
Kpm::find_tetrahedron_gaps(const std::vector<KPoint>& points, const MomentCache& samples) const
{
  // A gap candidate must have little spectral weight at every mesh vertex.
  const double mass_floor = 1e-3;
  const double min_group_mass = 0.25;
  std::vector<double> candidates;
  if (_custom_tetrahedron_gap)
    candidates.push_back(_tetrahedron_gap_energy);
  else
  {
    constexpr int grid_size = 2049;
    // A coarse spectrum locates candidate plateaus. Validate with all moments below.
    const int pilot_moments = std::min(_num_moments, 2048);
    const double width_factor = std::acos(-1.0) / pilot_moments;
    double lower = std::numeric_limits<double>::infinity();
    double upper = -lower;
    double largest_width = 0.0;
    for (const auto& point : points)
    {
      const auto& sample = samples.at(point.cartesian);
      lower = std::min(lower, sample.center - sample.half_width);
      upper = std::max(upper, sample.center + sample.half_width);
      largest_width = std::max(largest_width, width_factor * sample.half_width);
    }
    std::vector<double> energies(grid_size);
    for (int i = 0; i < grid_size; ++i)
    {
      const double fraction = static_cast<double>(i) / (grid_size - 1);
      energies[i] = (1.0 - fraction) * lower + fraction * upper;
    }

    const int workers = worker_count(points.size());
    struct GapScan
    {
      std::vector<double> left, right, bin_mass, idos;
    };
    const std::vector<double> infinite(grid_size - 1, std::numeric_limits<double>::infinity());
    std::vector<GapScan> scans(workers, {infinite, infinite,
        std::vector<double>(grid_size - 1), std::vector<double>(grid_size)});
    parallel_jobs(points.size(), workers, [&](std::size_t index, int worker)
    {
      const auto& sample = samples.at(points[index].cartesian);
      auto& scan = scans[worker];
      const int status = kpm_sample_idos(pilot_moments, sample.moments.data(),
          sample.center, sample.half_width, grid_size, energies.data(), scan.idos.data());
      if (status != 0)
        throw SolveFailedException(kpm_error(status));

      for (int i = 0; i < grid_size - 1; ++i)
      {
        scan.left[i] = std::min(scan.left[i], scan.idos[i]);
        scan.right[i] = std::min(scan.right[i], sample.moments.front() - scan.idos[i + 1]);
        scan.bin_mass[i] = std::max(scan.bin_mass[i], scan.idos[i + 1] - scan.idos[i]);
      }
    });

    auto& combined = scans.front();
    for (int worker = 1; worker < workers; ++worker)
      for (int i = 0; i < grid_size - 1; ++i)
      {
        combined.left[i] = std::min(combined.left[i], scans[worker].left[i]);
        combined.right[i] = std::min(combined.right[i], scans[worker].right[i]);
        combined.bin_mass[i] = std::max(combined.bin_mass[i], scans[worker].bin_mass[i]);
      }

    int start = 0;
    for (int i = 0; i < grid_size; ++i)
    {
      if (i < grid_size - 1 && combined.bin_mass[i] <= mass_floor &&
          combined.left[i] >= min_group_mass && combined.right[i] >= min_group_mass)
        continue;

      if (i > start && energies[i] - energies[start] >= 2.0 * largest_width)
        candidates.push_back(0.5 * energies[start] + 0.5 * energies[i]);
      start = i + 1;
    }
  }

  std::vector<double> gaps;
  std::vector<double> previous_counts(points.size(), 0.0), counts(points.size());
  for (const double candidate : candidates)
  {
    bool resolved = true;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
      const auto& sample = samples.at(points[i].cartesian);
      const double margin = 2.0 * std::acos(-1.0) * (sample.half_width / _num_moments);
      const std::array<double, 2> bounds{candidate - margin, candidate + margin};
      std::array<double, 2> dos, idos;
      const int status = kpm_reconstruct_dos(_num_moments, sample.moments.data(),
          sample.center, sample.half_width, 2, bounds.data(), dos.data(), idos.data());
      if (status != 0)
        throw SolveFailedException(kpm_error(status));
      if (idos[0] - previous_counts[i] < min_group_mass ||
          sample.moments.front() - idos[1] < min_group_mass || idos[1] - idos[0] > mass_floor)
      {
        resolved = false;
        break;
      }
      counts[i] = idos[1];
    }
    if (resolved)
    {
      gaps.push_back(candidate);
      previous_counts.swap(counts);
    }
    else if (_custom_tetrahedron_gap)
      throw SolveFailedException("KPM tetrahedron_gap_energy is not resolved inside a common gap.");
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
  const double states = samples.at(points.front().cartesian).moments.front();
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
    const auto& sample = samples.at(points[i].cartesian);
    auto& spectrum = spectra[i];
    spectrum.quantiles.resize(static_cast<std::size_t>(num_quantiles) * num_intervals);
    spectrum.masses.resize(num_intervals);
    const int status = kpm_spectral_quantiles(_num_moments, sample.moments.data(),
        sample.center, sample.half_width, num_quantiles, num_gaps, gaps.empty() ? &unused_gap : gaps.data(),
        spectrum.quantiles.data(), spectrum.masses.data());
    if (status != 0)
      throw SolveFailedException(kpm_error(status));
  });

  double volume = 0.0;
  for (const auto& tetrahedron : tetrahedra)
    volume += tetrahedron.volume;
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

  Messages::info("KPM tetrahedra integrated: " + std::to_string(tetrahedra.size()));
  const auto filename = get_output_directory() + "/kpm_dos.dat";
  std::ofstream output(filename);
  if (!output)
    throw SolveFailedException("Cannot open '" + filename + "' for writing.");
  output << std::setprecision(16)
         << "# Linear tetrahedron DOS from KPM spectral quantiles\n"
         << "# tetrahedra " << tetrahedra.size() << " k_points " << points.size()
         << " quantiles_per_interval " << num_quantiles << '\n'
         << "# total spectral weight (states) " << total_weight << '\n';
  output << "# Gap split energies (eV)";
  for (const double gap : gaps)
    output << ' ' << gap;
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
