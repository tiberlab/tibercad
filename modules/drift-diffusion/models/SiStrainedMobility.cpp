/*  
 * This file is part of the tiberCAD module driftdiffusion.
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
 * \file SiStrainedMobility.C
 * \brief tiberCAD driftdiffusion module implementation.
 *
 * \note This file is part of module driftdiffusion.
 */


#include "SiStrainedMobility.h"
#include "DriftDiffusionProperties.h"

#include "tibercad/io/Database.h"

#include "tibercad/module/TiberModule.h"




SiStrainedMobility::SiStrainedMobility(const ModelOptions& options)
  : MobilityModelInterface(options),
    mu0_(1000),
    exp_(1),
    _alpha_c(0), _beta_c(0), _gamma_c(1),
    _alpha_t(0), _beta_t(0), _gamma_t(1)
{
}


void
SiStrainedMobility::do_init(void)
{
  const auto database = material_options("mobility/constant");
  const auto db = database.value_or(Database());
  const auto carrier = get_carrier_type() == 'e' ? 0u : 1u;
  read_option("mu_max", mu0_, db, carrier, database.has_value(),
      {std::string("mu_") + get_carrier_type(), "mu"});
  if (database)
    exp_ = 0.0;
  read_option("exponent", exp_, db, carrier, false);

  // this is for holes only!
  get_parameter("alpha_c", _alpha_c);
  get_parameter("beta_c", _beta_c);
  get_parameter("gamma_c", _gamma_c);
  get_parameter("alpha_t", _alpha_t);
  get_parameter("beta_t", _beta_t);
  get_parameter("gamma_t", _gamma_t);

  std::string sim_name = "";
  get_parameter("strain_simulation", sim_name);
  _strain.set_simulation(sim_name);

}



double
SiStrainedMobility::get_mobility(void)
{
  Tensor2 strain(0);
  _strain.get_strain(get_driftdiffusionproperties().get_element(),
      get_driftdiffusionproperties().get_coordinates(), strain);

  // assume always along x direction
  double eps = strain(1,1);

  double mob = mu0_;

  double a = _alpha_c;
  double b = _beta_c;
  double g = _gamma_c;
  if (eps > 0)
  {
    a = _alpha_t;
    b = _beta_t;
    g = _gamma_t;
  }

  double egeps = exp(g*eps);
  mob += a * (1 - egeps) / (1 + b*egeps);


  double T = get_driftdiffusionproperties().get_lattice_temperature();
  return mob * std::pow(T / T0, -exp_);
}



void
SiStrainedMobility::get_mobility_derivatives(std::vector<double>& dm)
{
  dm[0] = dm[1] = dm[2] = 0.0;
}


