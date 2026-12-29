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
 * \file GmpKGrid.h
 * \brief Generalized Monkhorst-Pack grids and symmetry reduction.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_GMP_K_GRID_H
#define TC_KPM_GMP_K_GRID_H

#include <array>
#include <cstddef>
#include <vector>

namespace kpm
{
  using Coordinates = std::array<double, 3>;
  using Lattice = std::array<Coordinates, 3>;

  struct Site
  {
    Coordinates position;
    int type;
  };

  enum class GridSymmetry { none, time_reversal, crystal, crystal_and_time_reversal };

  struct GmpOptions
  {
    double min_distance = 0.0;
    int min_total_kpoints = 1;
    double symmetry_tolerance = 1e-5;
    bool auto_shift = false;
    GridSymmetry symmetry = GridSymmetry::none;
  };

  struct WeightedPoint
  {
    Coordinates fractional;
    int multiplicity;
  };

  struct GmpTetrahedron
  {
    std::array<std::size_t, 4> vertices;
    std::size_t multiplicity;
  };

  struct GmpGrid
  {
    std::vector<WeightedPoint> points;
    double min_distance;
    int irreducible_count;
    int symmetry_count;
    bool shifted;
    std::vector<GmpTetrahedron> tetrahedra;
  };

  // Cell vectors and sites are in the same Cartesian length units. All points
  // are returned in the input reciprocal basis. Zero multiplicity marks the
  // other members of an orbit whose weight is assigned to its representative.
  // Optional equal-volume tetrahedra index representatives in points.
  GmpGrid make_gmp_grid(const Lattice& cell, const std::vector<Site>& sites,
      const GmpOptions& options, bool with_tetrahedra = false);
}

#endif
