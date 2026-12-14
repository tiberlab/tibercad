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
 * \file ExcitonGaussDOS.C
 * \brief tiberCAD common module implementation.
 *
 * \note This file is part of module common.
 */


#include "ExcitonGaussDOS.h"
#include "tibercad/physics/Constants.h"
#include "tibercad/physics/Material.h"
#include "tibercad/math/TiberMath.h"
#include "tibercad/io/Database.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SimulationOptions.h"
#include "tibercad/io/Messages.h"

#include "tibercad/module/TiberModule.h"


using namespace std;

ExcitonGaussDOS::ExcitonGaussDOS(const ModelOptions& options) :
  DensityOfStates(options),
  _J(0.0),
  _R(0.2),
  _sigma(0.2),
  _energy(1.0),
  _order(64)
{
}



void
ExcitonGaussDOS::do_init(void)
{
  const bool bulk = get_owner()->get_type() != PhysicalObject::BOUNDARY;
  const auto gap = bulk ? get_database().for_section("bandgap") : Database();
  if (bulk)
  {
    double mp = 1.0, mn = 1.0;
    get_database().for_section("valenceband").read_option("m_dos", mp);
    get_database().for_section("conductionband").read_option("m_dos", mn);
    effective_mass()[0] = mn + mp;

    _energy = 1.0;
    read_const_option("Eg_G", _energy, gap);
    gap.read_option("exciton_binding_energy", _R);
  }

  const auto db = bulk ? get_database_section("density_of_states/exciton_gauss") : Database();
  // Preserve the input aliases for binding energy and the unbound level.
  db.read_option("exciton_binding_energy", _R);
  read_const_option("R", _R);
  read_const_option("exciton_binding_energy", _R);

  if (_R < 0)
    throw InitFailedException("Exciton binding energy cannot be negative");

  read_const_option("sigma", _sigma, db);
  _J = get_spin();
  read_const_option("spin", _J, db);
  read_const_option("N0", effective_dos(), db);
  if (has_option("N0") || db.has_value("N0"))
    fixed_dos() = true;

  db.read_option("exciton_energy", _energy);
  read_const_option("level", _energy);
  read_const_option("exciton_energy", _energy);

  if (_R > _energy)
    throw InitFailedException("Exciton binding energy cannot be greater than band gap");

  reference_energy()[0] = _energy - _R;
}

void
ExcitonGaussDOS::do_reinit(void)
{

}
void
ExcitonGaussDOS::do_print_info(void)
{
  ostringstream os;
  os << "Exciton energy = " <<  _energy << " eV\n"
     << "Binding energy = " << _R << " eV\n";
  Messages::info(os.str());
}



void
ExcitonGaussDOS::calculate_density_and_derivative(std::vector<double>& result, double Ef, double Epot,
    double kT, double kTlattice, const Elem* elem, const Point& p) const
{

  double dens, der, der2;
  double N0 = (2.0*_J + 1.0) * get_effective_dos();

  std::vector<double> x, y, dy;
  x.reserve(_order + 1);
  y.reserve(_order + 1);
  dy.reserve(_order + 1);

  double s = 1.0 / sqrt(2.0);
  double xM = 4.0 * s;
  double x0 = -xM;
  double step = (xM - x0) / _order;

  for (unsigned int i=0; i <= _order; i++)
    x.push_back(i*step + x0);

  double fac = 1.0 / sqrt(M_PI);
  double beta = 1.0 / kT;

  for (auto val : x)
  {
    double f = _f(val, -Ef, kT);
    double gauss = exp( - val * val);
    double g = fac * gauss * f;

    y.push_back(g);
    dy.push_back(- beta * g * (f+1.0));
  }

  dens = N0 * _trapez(x, y);
  if (result.size() > 1)
    der  = -N0 * _trapez(x, dy);
  if (result.size() > 2)
    der2 = 0; //TODO

/*
  double s = 0.5 * _sigma * _sigma / kT;
  double arg = (s - energy - Ef)/kT;
  dens = (2.0*_J + 1.0) * N0 * exp(arg);
  der =  -dens / kT;
*/

  result[0] = dens;
  if (result.size() > 1)
    result[1] = der;
  if (result.size() > 2)
    result[2] = der2;
}


double
ExcitonGaussDOS::_f(double x, double Ef, double kT) const
{
  double energy = get_reference_energy()[0];

  double x0 = energy / _sigma / sqrt(2.0);
  double xf = Ef / _sigma / sqrt(2.0);

  if (x <= -(x0+xf))
    return 0.0;

  double beta = 1.0/kT;
  double arg = beta * _sigma * sqrt(2.0) * (x + x0 + xf);
  double exponential = exp(arg);
  double f = 1.0 / (exponential - 1.0);

  return f;
}

double
ExcitonGaussDOS::_trapez(std::vector<double>& x, std::vector<double>& y) const
{
  assert(x.size() == y.size());

  double integral = 0.0;

  for (unsigned int i = 1; i<x.size(); i++)
    integral += (y[i-1]+y[i])*(x[i]-x[i-1]) * 0.5;

  return integral;
}














