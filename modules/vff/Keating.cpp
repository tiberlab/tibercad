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
 * \file Keating.C
 * \brief tiberCAD vff module implementation.
 *
 * \note This file is part of module vff.
 */

#include "Keating.h"
#include "tibercad/io/Database.h"
#include "tibercad/io/Messages.h"

#include <sstream>

using namespace std;


void
Keating::do_init(void)
{
  const auto db = get_database().for_section("lattice");
  read_const_option("a", _a, db, true);
  if (get_material()->get_structure() == "zb")
    {
      double d = _a * (sqrt(3.0) / 4.0) * 10.0;
      _d_0 = d; _d_1 = d;
      double teta = -1.0 / 3.0;
      _costeta_0 = teta; _costeta_1 = teta;
    }
  if (get_material()->get_structure() == "wz")
    {
      read_const_option("c", _c, db, true);
      read_const_option("u", _u, db, true);

      _d_1 = _c * _u * 10.0;
      double v = 1.0 - 2.0 * _u;
      double sq_3 = sqrt(3.0);
      _d_0 = (sqrt(3.0 * _c * _c * v * v + 4.0 * _a * _a) / (2.0 * sq_3)) * 10.0;
      //cerr << "d0 = " << _d_0 << " d1 = " << _d_1 << endl;

      _costeta_1 = (-1.0 * sq_3 * _c * v) / sqrt(3.0 * _c * _c * v * v + 4.0 * _a * _a);
      _costeta_0 = (3.0 * _c * _c * v * v - 2.0 * _a * _a) / (3.0 * _c * _c * v * v + 4.0 * _a * _a);
      //cerr << "costeta_0 = " << _costeta_0 << " costeta_1 = " << _costeta_1 << endl;
    }

}


void
Keating::read_force_constants(const Database& db)
{
  const auto& structure = get_material()->get_structure();
  const auto read_pair = [&](const string& name, double& first, double& second)
  {
    double shared = 0.0;
    read_const_option(name, shared, db);
    first = second = shared;
    if (structure == "wz")
    {
      // A shared input value overrides directional defaults from the database.
      if (has_option(name))
      {
        read_const_option(name + "_0", first);
        read_const_option(name + "_1", second);
      }
      else
      {
        read_const_option(name + "_0", first, db);
        read_const_option(name + "_1", second, db);
      }
    }
  };
  read_pair("alpha", _alpha_0, _alpha_1);
  read_pair("beta", _beta_0, _beta_1);
}

void
Keating::do_print_info(void)
{
  if (get_material()->get_structure() == "zb")
  {
    ostringstream os;
    os << "Keating parameters: alpha = " <<
        get_alpha_0() << ", beta = " << get_beta_0();
    Messages::info(os.str());
  }
  else if (get_material()->get_structure() == "wz")
  {
    ostringstream os;
    os << "Keating parameters: alpha_0 = " <<
        get_alpha_0() << ", alpha_1 = " <<
        get_alpha_1() << ", beta_0 = " <<
        get_beta_0() << ", beta_1 = " << get_beta_1();
    Messages::info(os.str());
  }
}
