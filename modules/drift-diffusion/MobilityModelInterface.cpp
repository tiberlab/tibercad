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
 * \file MobilityModelInterface.C
 * \brief tiberCAD driftdiffusion module implementation.
 *
 * \note This file is part of module driftdiffusion.
 */


#include "MobilityModelInterface.h"
#include "tibercad/physics/Material.h"


MobilityModelInterface*
MobilityModelInterface::create(const std::string& name, const Material* mat,
    const ModelOptions& options)
{
  return PhysicalModel::create<MobilityModelInterface>("mobility_" + name, mat, options);
}


std::optional<Database>
MobilityModelInterface::material_options(const std::string& section)
{
  if (get_owner()->get_type() == PhysicalObject::BOUNDARY)
    return std::nullopt;

  return get_database_section(section);
}
