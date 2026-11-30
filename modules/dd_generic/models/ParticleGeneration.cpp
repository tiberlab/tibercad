/*  
 * This file is part of the tiberCAD module dd_generic.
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
 * along with tiberCAD. If not, see <http://www.gnu.org/licenses/>.
 */

/*!
 * \file ParticleGeneration.cpp
 * \brief tiberCAD dd_generic module implementation.
 *
 * \note This file is part of module dd_generic.
 */



#include "ParticleGeneration.h"
#include "DriftDiffusionProperties.h"
#include "tibercad/io/Messages.h"

#include "tibercad/module/TiberModule.h"

#include <cmath>
#include <utility>


using namespace std;

void
ParticleGeneration::do_init(void)
{
  RecombinationModelInterface::do_init();

  if ((get_carrier_names().size() != 2) && (get_carrier_names().size() != 1))
    throw InitFailedException("Particle generation model needs exactly "
        "one or two carriers");

  get_parameter("A", _A);
  get_parameter("Ep", _Ep);
  get_parameter("x0", _x0);
  get_parameter("xp", _xp);
  get_parameter("b", _b);
  get_parameter("multiplier", _multiplier);

  get_option("direction", _direction);

  if (_direction.norm() == 0)
    throw InitFailedException("Particle generation: beam direction "
        "must not be zero");
  _direction /= _direction.norm();

  if (_Ep <= 0)
    throw InitFailedException("Particle generation: pair generation "
        "energy Ep must be positive");

  if (_xp <= 0)
    throw InitFailedException("Particle generation: penetration depth "
        "xp must be positive");
}

void
ParticleGeneration::calculate_rate_and_derivatives(std::vector<double>& R,
    std::vector<std::vector<double>>& dPotentials)
{
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  // distance from the entry point along the beam direction
  const double d = dd.get_coordinates() * _direction - _x0;

  double rate = 0;
  if ((d >= 0) && (d < _xp))
    rate = _multiplier * _A / _Ep * pow((_xp - d) / _xp, -_b);

  const size_t nc = dd.n_known_carriers();

  if (get_carrier_names().size() == 1)
  {
    ID id1 = this->get_carrier_ids()[0];

    R[id1] = -rate;
    dPotentials[id1][id1] = 0;
    dPotentials[id1][nc] = 0;
  }
  else
  {
    // energies are referred to negatively charged particles, so
    // taking away one negative carrier means adding one 'hole'

    ID id1 = this->get_carrier_ids()[0];
    ID id2 = this->get_carrier_ids()[1];

    double E1  = dd.get_carrier_properties(id1)->get_band_edge();
    double E2  = dd.get_carrier_properties(id2)->get_band_edge();

    if (E1 > E2)
      swap(id1, id2);

    double ch1 = dd.get_carrier_properties(id1)->get_charge();
    double ch2 = dd.get_carrier_properties(id2)->get_charge();

    // lower state: a hole is generated, an electron-like carrier is removed
    double sign1 = (ch1 > 0) ? -1 : 1;
    // upper state: an electron-like carrier is generated, a hole is removed
    double sign2 = (ch2 > 0) ? 1 : -1;

    R[id1] = sign1 * rate;
    R[id2] = sign2 * rate;

    dPotentials[id1][id1] = 0;
    dPotentials[id1][id2] = 0;
    dPotentials[id2][id1] = 0;
    dPotentials[id2][id2] = 0;
    dPotentials[id1][nc] = 0;
    dPotentials[id2][nc] = 0;
  }

}
