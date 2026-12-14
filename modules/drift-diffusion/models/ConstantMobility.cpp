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
 * \file ConstantMobility.C
 * \brief tiberCAD driftdiffusion module implementation.
 *
 * \note This file is part of module driftdiffusion.
 */


#include "ConstantMobility.h"
#include "DriftDiffusionProperties.h"

#include "tibercad/io/Database.h"

#include "tibercad/module/TiberModule.h"




void
ConstantMobility::do_init(void)
{
  const auto database = material_options("mobility/constant");
  const auto db = database.value_or(Database());
  const auto carrier = get_carrier_type() == 'e' ? 0u : 1u;
  read_option("mu_max", mu0_, db, carrier, database.has_value(),
      {std::string("mu_") + get_carrier_type(), "mu"});
  if (database)
    exp_ = 0.0;
  read_option("exponent", exp_, db, carrier, false);
}



double
ConstantMobility::get_mobility(void)
{
  double T = get_driftdiffusionproperties().get_lattice_temperature();
  return mu0_ * std::pow(T / T0, -exp_);
}



void
ConstantMobility::get_mobility_derivatives(std::vector<double>& dm)
{
  dm[0] = dm[1] = dm[2] = 0.0;
}

void
ConstantMobility::get_derivative_grad_potential(libMesh::RealGradient& dm)
{
  dm.zero();
}

void
ConstantMobility::get_derivative_grad_fermi(libMesh::RealGradient& dm)
{
  dm.zero();
}

