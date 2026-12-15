/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_FAST_CHEB_DATA_H
#define TC_KPM_FAST_CHEB_DATA_H
#include <array>
#include <cstddef>
#include <complex>
namespace kpm {
// Host-only descriptor passed opaquely through the Fortran C interface.
// Nodes and Jackson factors are uploaded once per compatible CUDA plan.
constexpr int fastcheb_stencil=24;
struct FastChebNode {
  double theta=0;
  std::size_t first=0;
  double weights[fastcheb_stencil]{};
};
struct FastChebData {
  int orders=0,initial_full=0,final_full=0,initial_bins=0,final_bins=0;
  std::size_t angular_size=0,correlation_size=0;
  double center=0,half=0,initial_origin=0,initial_end=0,final_origin=0,final_end=0;
  double step=0,initial_tail=0,final_tail=0,workspace_mb=0;
  const FastChebNode* initial_nodes=nullptr;
  const FastChebNode* final_nodes=nullptr;
  const double* jackson=nullptr;
  const double* initial_tail_basis=nullptr;
  const double* final_tail_basis=nullptr;
  const double* initial_bin_basis=nullptr;
  const double* final_bin_basis=nullptr;
  // Optional lower-order auxiliary transform of the SAME retained histories.
  // Host-only link; kernels never dereference it.
  const FastChebData* auxiliary=nullptr;
  bool reset=false,download=false,preprojected=false;
  std::complex<double>* product=nullptr;
  double* initial_edge=nullptr;
  double* final_edge=nullptr;
  double* corner=nullptr;
};
}
#endif
