/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#ifndef TC_KPM_H
#define TC_KPM_H

#include "tibercad/module/SimulationInterface.h"

#include "libmesh/point.h"

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

class EigenvalueProblem;

class TC_DLLOCAL Kpm : public SimulationInterface
{
  public:
    explicit Kpm(const ModelOptions& options);

  protected:
    void do_init() override;
    void do_solve() override;
    // DOS is written during solve and has no spatial data to plot.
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

    using MomentCache = std::map<libMesh::Point, SpectrumMoments>;

    struct Tetrahedron
    {
      std::array<libMesh::Point, 4> vertices;
      double volume;
    };

    std::vector<KPoint> build_k_grid(std::vector<Tetrahedron>& tetrahedra);
    std::vector<double> find_tetrahedron_gaps(const std::vector<KPoint>& points,
        const MomentCache& samples) const;
    void write_tetrahedron_dos(const std::vector<KPoint>& points,
        const std::vector<Tetrahedron>& tetrahedra, const MomentCache& samples,
        const std::vector<double>& energies, const std::vector<double>& reference_idos);
    void compute_moments(const libMesh::Point& k, std::int64_t& seed,
        MomentCache& samples, double& moment_seconds);

    EigenvalueProblem* _hamiltonian = nullptr;
    std::string _atomistic_name;
    std::array<unsigned int, 3> _number_of_elements{};
    int _num_moments = 1024;
    int _num_probes = 8;
    int _num_energies = 1001;
    int _seed = 12345;
    bool _use_gpu = false;
    bool _custom_energy_range = false;
    double _tetrahedron_gap_energy = 0.0;
    int _tetrahedron_quantiles = 0;
    bool _custom_tetrahedron_gap = false;
    bool _use_tetrahedra = false;
    double _energy_min = 0.0;
    double _energy_max = 0.0;
};

#endif
