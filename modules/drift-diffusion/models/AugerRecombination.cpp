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
 * \file AugerRecombination.C
 * \brief tiberCAD driftdiffusion module implementation.
 *
 * \note This file is part of module driftdiffusion.
 */


#include "AugerRecombination.h"
#include "DriftDiffusionProperties.h"
#include "tibercad/io/Database.h"
#include "tibercad/physics/PhysicalObject.h"

#include "tibercad/module/TiberModule.h"


AugerRecombination::AugerRecombination(const ModelOptions& options)
  : RecombinationModelInterface(options),
    _An(6.7000e-32),
    _Ap(7.2000e-32),
    _Bn(2.4500e-31),
    _Bp(4.5000e-33),
    _Cn(-2.2000e-32),
    _Cp(2.6300e-32),
    _Hn(3.46667),
    _Hp(8.25688),
    _N0n(1.0000e+18),
    _N0p(1.0000e+18),
    _fixed_Cn(false),
    _fixed_Cp(false)
{
  set_name("Auger");
}


void
AugerRecombination::do_init(void)
{
  const auto db = get_bulk_database("recombination/auger");
  const bool bulk = get_owner()->get_type() != PhysicalObject::BOUNDARY;
  _fixed_Cn = has_parameter("Cn") || db.has_value("Cn");
  _fixed_Cp = has_parameter("Cp") || db.has_value("Cp");

  const auto read_pair = [&](const char* name, double& electron, double& hole,
      bool required = false)
  {
    std::vector<double> pair{bulk ? 0.0 : electron, bulk ? 0.0 : hole};
    read_const_option(name, pair, db, required);
    if (pair.size() != 2)
      throw InitFailedException(std::string("Auger coefficient '") + name +
          "' requires an electron/hole pair");
    electron = pair[0];
    hole = pair[1];
  };

  read_pair("A", _An, _Ap, bulk && !(_fixed_Cn && _fixed_Cp));
  read_pair("B", _Bn, _Bp);
  read_pair("C", _Cn, _Cp);
  read_pair("H", _Hn, _Hp);
  read_pair("N0", _N0n, _N0p);
  if (_fixed_Cn)
    read_option("Cn", _Cn, db);
  if (_fixed_Cp)
    read_option("Cp", _Cp, db);
}


inline
double
AugerRecombination::get_Cn(void)
{
  double Cn = _Cn;
  if (!_fixed_Cn)
  {
    const DriftDiffusionProperties& dd = get_driftdiffusionproperties();
    double T = dd.get_lattice_temperature() / T0;
    double tmp = _An + _Bn * T + _Cn * T * T;
    Cn = tmp * std::exp(-dd.get_electron_density() / _N0n);
  }
  return Cn;
}

inline
double
AugerRecombination::get_Cp(void)
{
  double Cp = _Cp;
  if (!_fixed_Cp)
  {
    const DriftDiffusionProperties& dd = get_driftdiffusionproperties();
    double T = dd.get_lattice_temperature() / T0;
    double tmp = _Ap + _Bp * T + _Cp * T * T;
    Cp = tmp * std::exp(-dd.get_electron_density() / _N0p);
  }
  return Cp;
}



void
AugerRecombination::get_net_recombination_rates(double& recomb_e,
    double& recomb_h)
{
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  double T = dd.get_lattice_temperature();
  double Efn  = -dd.get_electron_electro_chemical_potential();
  double Efp  = -dd.get_hole_electro_chemical_potential();
  long double n  = dd.get_electron_density();
  long double p  = dd.get_hole_density();
  long double np = n * p;

  long double g = 1.0 - exp((Efp - Efn) / T);

  double Cn = get_Cn();
  double Cp = get_Cp();

  long double A = Cn * n;
  long double B = Cp * p;
  recomb_e = recomb_h = (A + B) * np * g;
}



void
AugerRecombination::get_net_recombination_rate_derivatives(
    std::vector<double>& recomb_e, std::vector<double>& recomb_h)
{
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  double T = dd.get_lattice_temperature();
  double Efn  = -dd.get_electron_electro_chemical_potential();
  double Efp  = -dd.get_hole_electro_chemical_potential();
  long double n  = dd.get_electron_density();
  long double p  = dd.get_hole_density();
  long double np = n * p;

  long double e = exp((Efp - Efn) / T);
  long double g = 1 - e;

  double Cn = get_Cn();
  double Cp = get_Cp();

  long double A = Cn * n;
  long double B = Cp * p;

  long double dRedn = (2*A + B) * p * g;
  long double dRedp = (2*B + A) * n * g;
  long double dRedEfn = -(A + B) * np * e / T;
  long double dRedEfp = -dRedEfn;

  recomb_e[0] = recomb_h[0] = dRedn;
  recomb_e[1] = recomb_h[1] = dRedp;
  recomb_e[2] = recomb_h[2] = dRedEfn;
  recomb_e[3] = recomb_h[3] = dRedEfp;
}




