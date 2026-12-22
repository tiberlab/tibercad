/*  
 * This file is part of the tiberCAD module vff.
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
 * \file UserKeating.C
 * \brief tiberCAD vff module implementation.
 *
 * \note This file is part of module vff.
 */

#include "UserKeating.h"
#include "tibercad/io/Database.h"

#include "tibercad/module/TiberModule.h"


UserKeating::UserKeating(const ModelOptions& options):
Keating(options)
{

}

void
UserKeating::do_init(void)
{
  Keating::do_init();
  read_force_constants(get_database_section("keating"));

  const auto& options = get_options();
  const auto* material = get_material();
  for (auto it = options.submodels_begin("component"); it != options.submodels_end("component"); ++it)
  {
    const auto& component = it->second;
    if (component.get_name() != material->get_name())
      continue;

    const auto override_pair = [&](const std::string& name, double& first, double& second)
    {
      if (component.find_option(name))
      {
        component.read_option(name, first);
        second = first;
      }
      if (material->get_structure() == "wz")
      {
        component.read_option(name + "_0", first);
        component.read_option(name + "_1", second);
      }
    };
    override_pair("alpha", alpha_0(), alpha_1());
    override_pair("beta", beta_0(), beta_1());
  }
}
