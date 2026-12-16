/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_OPTICS_OPTIONS_H
#define TC_KPM_OPTICS_OPTIONS_H
#include <array>
#include <string>
namespace kpm {
struct OpticalOptions {
  std::array<double,2> valence{},conduction{},photon{};
  std::array<double,3> polarization{1,0,0};
  bool isotropic=true,ground_state=true,auto_fermi=false,fermi_probes_explicit=false;
  bool workspace_auto=true,block_auto=true,adaptive_k=false;
  double k_tolerance=0.02;
  std::string k_refinement_target="all";
  int k_max_points=4096,k_max_depth=12;
  int fermi_probes=8,fermi_max_steps=512;
  double ionized_doping=0,fermi_tolerance=1e-6,density_tolerance=1e-3;
  double electron_density=0,hole_density=0,log_electron_density=0,log_hole_density=0;
  double fermi_sampling_error=0;
  int moments=256,probes=8,seed=12345,initial_bins=512,final_bins=512,photon_points=501,block_size=0;
  double temperature=300,mu_v=0,mu_c=0,refractive_index=1,workspace_mb=0;
  double tbpm_broadening=0,tbpm_time_step=0; // 0 selects spectral-bound defaults; eV and fs.
  std::string method="auto",save_cache="none",load_cache_from;
};
}
#endif
