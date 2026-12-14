/*  
 * This file is part of the tiberCAD module elasticity.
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
 * \file ThermalStress.C
 * \brief tiberCAD elasticity module implementation.
 *
 * \note This file is part of module elasticity.
 */


#include "ThermalStress.h"
#include "tibercad/physics/Material.h"
#include "tibercad/io/Database.h"
#include "tibercad/base/SimulationOptions.h"
#include "tibercad/math/TensorOperators.h"

#include "tibercad/module/TiberModule.h"


using namespace std;


ThermalStress::ThermalStress(const ModelOptions& options) :
    BodyForceModel(options)
{
}

ThermalStress::~ThermalStress(void)
{

}


void
ThermalStress::do_init(void)
{
  const auto db = get_database().for_section("lattice");

  _ref_temp = SimulationOptions::temperature;
  read_option("reference_temperature", _ref_temp, db);

  read_const_option("thermal_expansion_coefficient", _alpha, db);
  read_const_option("thermal_coefficient", _alpha, db);

  std::string temp_sim;
  read_const_option("thermal_simulation", temp_sim);
  _temp.set_simulation(temp_sim);
}



 

void
ThermalStress::calculate(const libMesh::Elem* elem, const libMesh::Point& point)
{
  // get temperature
  double deltaT = _temp.get_temperature(elem, point, true) - _ref_temp;

  const libMesh::RealTensor& rotm = get_material()->get_rotation_matrix();


  // compute thermally induced strain
  libMesh::RealTensor strain(0);
  strain(0,0) = -_alpha(0) * deltaT;
  strain(1,1) = -_alpha(1) * deltaT;
  strain(2,2) = -_alpha(2) * deltaT;

  // rotate
  strain = rotm * (strain * rotm.transpose());

  set_strain_source(strain);
}

