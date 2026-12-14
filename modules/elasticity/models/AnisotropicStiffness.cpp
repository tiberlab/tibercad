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
 * \file AnisotropicStiffness.C
 * \brief tiberCAD elasticity module implementation.
 *
 * \note This file is part of module elasticity.
 */


#include "AnisotropicStiffness.h"
#include "tibercad/atomistic/BulkCrystal.h"
#include "tibercad/atomistic/CrystalDefs.h"
#include "tibercad/io/Database.h"
#include "tibercad/io/Messages.h"

#include "tibercad/module/TiberModule.h"

#include <sstream>


AnisotropicStiffness::AnisotropicStiffness(const ModelOptions& options):StiffnessModel(options)
{
}


void
AnisotropicStiffness::do_init(void)
{
  const auto db = get_database_section("elasticity");

  const auto* crystal = get_material()->get_bulk_crystal();
  // Preserve the cubic coefficient convention for materials without a crystal lattice.
  const auto lattice = crystal == nullptr ? "cP" : crystal->get_bravais_lattice();

  Tensor4DSym stiffness(0);
  const auto component = [&](unsigned int i, unsigned int j) -> double&
  {
    // Voigt order is xx, yy, zz, yz, xz, xy. Tensor4DSym applies the minor
    // and major symmetries to these Cartesian components.
    constexpr unsigned int axes[][2] = {{1,1}, {2,2}, {3,3}, {2,3}, {1,3}, {1,2}};
    return stiffness(axes[i-1][0], axes[i-1][1], axes[j-1][0], axes[j-1][1]);
  };
  const auto read = [&](unsigned int i, unsigned int j, bool required = true)
  {
    read_const_option("C" + std::to_string(i) + std::to_string(j), component(i, j), db, required);
  };

  if (lattice == "aP")
  {
    for (unsigned int i = 1; i <= 6; ++i)
      for (unsigned int j = i; j <= 6; ++j)
        read(i, j);
  }
  else
  {
    read(1, 1);
    read(1, 2);
    read(4, 4);

    switch (lattice.front())
    {
      case 'c':
        component(2, 2) = component(3, 3) = component(1, 1);
        component(1, 3) = component(2, 3) = component(1, 2);
        component(5, 5) = component(6, 6) = component(4, 4);
        break;

      case 'h':
      case 't':
      {
        read(1, 3);
        read(3, 3);
        component(2, 2) = component(1, 1);
        component(2, 3) = component(1, 3);
        component(5, 5) = component(4, 4);

        if (lattice.front() == 't')
        {
          read(6, 6);
          read(1, 6, false);
          component(2, 6) = -component(1, 6);
        }
        else
        {
          component(6, 6) = 0.5 * (component(1, 1) - component(1, 2));
          const auto& structure = get_material()->get_structure();
          const auto point_group = CrystalDefs::spacegroup_to_IS(structure);
          // Primitive trigonal space groups share hP with hexagonal space groups.
          if (lattice == "hR" || structure == "trigonal" || point_group == "3" ||
              point_group == "-3" || point_group == "32" || point_group == "3m" ||
              point_group == "-3m")
          {
            read(1, 4);
            read(1, 5, false);
            component(2, 4) = -component(1, 4);
            component(2, 5) = component(4, 6) = -component(1, 5);
            component(5, 6) = component(1, 4);
          }
        }
        break;
      }

      case 'o':
      case 'm':
        read(1, 3);
        read(2, 2);
        read(2, 3);
        read(3, 3);
        read(5, 5);
        read(6, 6);
        if (lattice.front() == 'm')
        {
          // The conventional monoclinic cell has its unique axis along y.
          read(1, 5);
          read(2, 5);
          read(3, 5);
          read(4, 6);
        }
        break;
    }
  }

  set_stiffness_constant(stiffness);

  rotate();

}


void
AnisotropicStiffness::do_print_info(void)
{
  Messages::info("Stiffness matrix (GPa, Voigt notation in calculation coordinates):");
  std::ostringstream matrix;
  matrix << get_stiffness();
  Messages::info(matrix.str());
}
