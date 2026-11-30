/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */

#ifndef TC_KPM_H
#define TC_KPM_H

#include "tibercad/module/SimulationInterface.h"

#include "libmesh/point.h"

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

    std::vector<KPoint> build_k_grid();

    EigenvalueProblem* _hamiltonian = nullptr;
    std::string _atomistic_name;
    int _k_grid_density = 4;
    int _num_moments = 1024;
    int _num_probes = 8;
    int _num_energies = 1001;
    int _seed = 12345;
    bool _custom_energy_range = false;
    double _energy_min = 0.0;
    double _energy_max = 0.0;
};

#endif
