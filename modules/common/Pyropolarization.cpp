/*  
 * This file is part of the tiberCAD module common.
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
 * \file Pyropolarization.C
 * \brief tiberCAD common module implementation.
 *
 * \note This file is part of module common.
 */


#include "Pyropolarization.h"
#include "tibercad/io/Database.h"
#include "tibercad/physics/Material.h"

#include "tibercad/module/TiberModule.h"



using namespace std;

void
Pyropolarization::do_init(void)
{
  const auto db = get_database_section("pyroelectricity");
  read_option("Pz", _Pz, db, false, initializer(&Pyropolarization::_initP));
}



void
Pyropolarization::_initP(void)
{
  PolarizationModel::do_init();

  set_polarization(libMesh::RealVectorValue(0.0, 0.0, _Pz));
  rotate();
}
