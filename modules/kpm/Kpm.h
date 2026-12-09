/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#ifndef TC_KPM_H
#define TC_KPM_H

#include "GmpKGrid.h"
#include "KpmMomentFile.h"
#include "KpmOptics.h"
#include "KpmTaskWorker.h"
#include "tibercad/module/SimulationInterface.h"

#include "libmesh/point.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <functional>
#include <string>
#include <vector>

class AtomisticStructure;
class EigenvalueProblem;

class TC_DLLOCAL Kpm : public SimulationInterface
{
  public:
    explicit Kpm(const ModelOptions& options);

  protected:
    void do_init() override;
    void do_solve() override;
    // KPM writes its selected outputs during solve.
    void do_plot() override {}

  private:
    struct KPoint
    {
      libMesh::Point cartesian;
      libMesh::Point scaled;
      double weight;
    };

    struct SpectrumMoments
    {
      double center = 0.0;
      double half_width = 0.0;
      std::vector<double> moments;
    };

    using MomentCache = std::map<libMesh::Point, const SpectrumMoments*>;

    struct Tetrahedron
    {
      std::array<libMesh::Point, 4> vertices;
      double volume;
      std::size_t multiplicity = 1;
    };

    struct GapInterval
    {
      double lower;
      double upper;
    };

    struct KPathPoint
    {
      libMesh::Point cartesian;
      libMesh::Point scaled;
      libMesh::Point folded;
      double distance;
      double cells;
      bool time_reversed;
    };

    const AtomisticStructure* kspace_structure();
    const ModelOptions& sampling_options() const;
    const ModelOptions& dispersion_options() const;
    std::vector<KPoint> build_gmp_grid(std::vector<Tetrahedron>& tetrahedra, bool atom_resolved,
        const std::string& resolved_output);
    ModelOptions kspace_options(ModelOptions options, std::array<unsigned int, 3>& periodic_axes,
        bool& atomistic);
    std::vector<KPathPoint> build_k_path();
    std::vector<double> energy_grid(const MomentCache& samples, bool spectral = false) const;
    void write_dos(const std::vector<KPoint>& points, const std::vector<Tetrahedron>& tetrahedra,
        const MomentCache& samples, const std::vector<double>& energies);
    void write_spectral_function(const std::vector<KPathPoint>& path, const MomentCache& samples,
        const std::vector<double>& energies);
    void report_spectral_gap(const std::vector<KPathPoint>& path,
        const std::vector<double>& energies, const std::vector<double>& valence,
        const std::vector<double>& conduction) const;
    std::vector<KPoint> build_k_grid(std::vector<Tetrahedron>& tetrahedra, bool atom_resolved = false,
        const std::string& resolved_output = "ldos");
    std::vector<GapInterval> find_tetrahedron_gaps(const std::vector<KPoint>& points,
        const MomentCache& samples) const;
    void write_tetrahedron_dos(const std::vector<KPoint>& points,
        const std::vector<Tetrahedron>& tetrahedra, const MomentCache& samples,
        const std::vector<double>& energies, const std::vector<double>& reference_idos);
    struct MomentRequest
    {
      const libMesh::Point& point;
      const libMesh::Point& scaled;
      double cells;
      std::int64_t seed;
      SpectrumMoments& sample;
      kpm::MomentFileRecord& record;
      bool time_reversed = false;
    };

    void select_ldos_atoms();
    void solve_ldos(const std::vector<KPoint>& points, const std::vector<Tetrahedron>& tetrahedra,
        const MomentCache& samples, const std::vector<double>& energies, double& moment_seconds,
        double& output_seconds);
    int assemble_csr(const libMesh::Point& point, std::vector<int>& rows,
        std::vector<int>& columns, std::vector<libMesh::Complex>& values, const ModelOptions* options = nullptr);

    std::string compute_moments(const libMesh::Point& folded, const std::vector<MomentRequest>& requests,
        double& moment_seconds, std::size_t processed, std::size_t total,
        const kpm::MomentFileRecord* validate = nullptr,
        const std::function<void()>& while_gpu = std::function<void()>());

    std::size_t compiled_object_size() const;
    void init_optics();
    void solve_optics();
    void solve_equilibrium_fermi(const std::vector<KPoint>& points,double volume,double weight_sum);
    bool _plot_optical_transitions=false, _plot_optical_absorption=false;
    bool _plot_spontaneous_emission=false, _plot_optical_gain=false;
    kpm::OpticalOptions _optics;

    EigenvalueProblem* _hamiltonian = nullptr;
    // Reset at every solve; environment changes between solves require reinit.
    bool _provider_sweep_ready = false;
    bool _provider_has_h = false;
    libMesh::Point _provider_point;
    struct PrefetchedCsr {
      bool ready = false;
      libMesh::Point point;
      int dimension = 0;
      std::vector<int> rows, columns;
      std::vector<libMesh::Complex> values;
    };
    PrefetchedCsr _prefetched;
    std::unique_ptr<kpm::TaskWorker> _gpu_worker;
    int _gpu_ordinal = 0;
    std::vector<int> _moment_ranks;
    std::vector<int> _unfold_group;
    std::vector<libMesh::Point> _unfold_positions;
    int _unfold_groups = 0, _unfold_orbitals = 0, _unfold_dimension = 0;
    bool _gpu_overlap = true, _pipeline_enabled = false, _gpu_worker_failed = false;
    std::string _atomistic_name;
    std::string _load_cache_from;
    std::array<unsigned int, 3> _number_of_elements{};
    int _num_moments = 1024;
    int _num_probes = 8;
    struct EnergyGridOptions
    {
      int points = 1001;
      bool custom = false;
      double lower = 0.0, upper = 0.0;
    };
    EnergyGridOptions _density_grid, _spectral_grid;
    int _seed = 12345;
    int _lanczos_steps = 0;
    enum class CacheSaveMode { none, overwrite, append };
    CacheSaveMode _save_cache = CacheSaveMode::none;
    bool _spectral_first = false;
    bool _plot_dos = false;
    bool _plot_ldos = false;
    std::vector<std::size_t> _ldos_atoms;
    bool _plot_spectral_function = false;
    kpm::GmpOptions _gmp_options;
    bool _gmp_sampling = false;
    bool _write_k_mesh = false;
    // Values passed to the Fortran moment kernel.
    enum class CpuParallel { automatic = 0, probe = 1, block = 2 };
    CpuParallel _cpu_parallel = CpuParallel::automatic;
    bool _use_gpu = false;
    int _gpu_devices = 0; // Auto: only devices visible in the allocated job.
    bool _use_bsr = false;
    bool _colored_probes = false;
    bool _detect_band_gap = false;
    double _guess_midgap_energy = 0.0;
    double _band_edge_peak_threshold = 0.01;
    double _tetrahedron_gap_energy = 0.0;
    int _tetrahedron_quantiles = 0;
    bool _custom_tetrahedron_gap = false;
    bool _use_tetrahedra = false;
};

#endif
