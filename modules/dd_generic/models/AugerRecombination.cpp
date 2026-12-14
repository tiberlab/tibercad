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
 * \file AugerRecombination.C
 * \brief tiberCAD dd_generic module implementation.
 *
 * \note This file is part of module dd_generic.
 */


#include "AugerRecombination.h"
#include "DriftDiffusionProperties.h"
#include "tibercad/io/Database.h"
#include "tibercad/physics/PhysicalObject.h"

#include "tibercad/module/TiberModule.h"


void
AugerRecombination::do_init(void)
{
  RecombinationModelInterface::do_init();

  if (get_carrier_names().size() != 2)
    throw InitFailedException("Auger recombination model needs exactly "
        "two recombining carriers");

  // look for electron and hole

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
    Cn = tmp * std::exp(-dd.get_q_density(this->get_carrier_ids()[0]) / _N0n);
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
    Cp = tmp * std::exp(-dd.get_q_density(this->get_carrier_ids()[1]) / _N0p);
  }
  return Cp;
}


void
AugerRecombination::calculate_rate_and_derivatives(std::vector<double>& R,
        std::vector<std::vector<double>>& dPotentials)
{
  ID id1 = this->get_carrier_ids()[0];
  ID id2 = this->get_carrier_ids()[1];

  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  //double E01 = dd.get_carrier_properties(id1)->get_band_edge();
  //double E02 = dd.get_carrier_properties(id2)->get_band_edge();

  const char ct1 = dd.get_carrier_properties(id1)->get_carrier_type();
  const char ct2 = dd.get_carrier_properties(id2)->get_carrier_type();

  if (ct1 != ct2)
  {
    // this is the standard direct recombination for electrons hole pairs
    if (ct1 != 'e')
      std::swap(id1, id2);

    double Efn = -dd.get_q_fermi_potential(id1);
    double Efp = -dd.get_q_fermi_potential(id2);
    double kT = dd.get_lattice_temperature();

    double n  = dd.get_q_density(id1);
    double p  = dd.get_q_density(id2);
    double dn  = dd.get_q_density_derivative(id1);
    double dp  = dd.get_q_density_derivative(id2);
    double qn = dd.get_carrier_properties(id1)->get_charge();
    double qp = dd.get_carrier_properties(id2)->get_charge();

    double exponential = exp((Efp - Efn) / kT);
    double stat_fac = 1.0 - exponential;

    double Cn = get_Cn();
    double Cp = get_Cp();

    double A = Cn * n;
    double B = Cp * p;
    double Rec = (A + B) * n * p * stat_fac;

    R[id1] = R[id2] = Rec;

    double dRedn = (2*A + B) * p * stat_fac;
    double dRedp = (2*B + A) * n * stat_fac;
    double dRedEfn = -(A + B) * n * p * exponential / kT;
    double dRedEfp = -dRedEfn;
    double dR0 = -dRedn - dRedp;
    double dR1 = dRedn * dn + dRedEfn;
    double dR2 = dRedp * dp + dRedEfp;

    dPotentials[id1][id1] = dR1;
    dPotentials[id1][id2] = dR2;
    dPotentials[id2][id1] = dR1;
    dPotentials[id2][id2] = dR2;
    dPotentials[id1][dd.n_known_carriers()] = dR0;
    dPotentials[id2][dd.n_known_carriers()] = dR0;
  }

}

