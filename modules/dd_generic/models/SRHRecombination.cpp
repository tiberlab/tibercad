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
 * \file SRHRecombination.C
 * \brief tiberCAD dd_generic module implementation.
 *
 * \note This file is part of module dd_generic.
 */


#include "SRHRecombination.h"
#include "DriftDiffusionProperties.h"
#include "tibercad/physics/misc/DensityOfStates.h"
#include "tibercad/profiles/ExternalProfile.h"
#include "tibercad/math/TiberMath.h"

#include "tibercad/physics/Material.h"
#include "tibercad/io/Database.h"


#include "tibercad/module/TiberModule.h"


using namespace std;

SRHRecombination::TrapAssisted::TrapAssisted(void) :
  m_trap(0.25)
{
}


double
SRHRecombination::TrapAssisted::get_gamma(double F, double T, double Et)
{
  if (Et == 0.0) return 0.0;

  double Et_kT = Et / T;
  double Kn_ref = 2.0/3.0 * Et_kT;
  double Kn = 4.0/3.0 * sqrt(2 * m_trap * Constants::electron_mass *
      Constants::e * Et * Et * Et) /
      (3 * Constants::hbar * F);

  double gamma = 0;

  if (Kn > Kn_ref)
  {
    double fg = sqrt(24 * Constants::electron_mass * m_trap * Constants::e * T * T * T) / Constants::hbar;
    gamma = 2 * sqrt(3*M_PI) * F / fg * exp(F*F/(fg*fg));
  }
  else
  {
    const double a1 = 0.3480242;
    const double a2 = -0.0958798;
    const double a3 = 0.7478556;
    //const double p1 = 0.47047; // ?
    const double p1 = 0.61685; // ?

    double ttn = 1.0 / (1 + p1 * (0.5 * Et_kT - Kn*0.75) / sqrt(Kn * 0.375));
    gamma = Et_kT * sqrt(2 * M_PI / (3 * Kn)) *
        (a1 * ttn + a2 * ttn * ttn + a3 * ttn * ttn * ttn) * exp(Et_kT - Kn);
  }

  return gamma;
}



SRHRecombination::SRHRecombination(const ModelOptions& options) :
  RecombinationModelInterface(options),
  _trap(false),
  _tau_n(1e-9),
  _tau_p(1e-9),
  _sigma_n(1e-15),
  _sigma_p(1e-15),
  _gen_TC(0.0),
  _gen_VT(0.0),
  _E_t(0.0),
  _density(1e16),
  _energy_reference('m'),
  _Talpha_e(0.0),
  _Talpha_h(0.0),
  _Tcoeff_e(0.0),
  _Tcoeff_h(0.0),
  _tat(nullptr),
  _dos(nullptr),
  _profile(nullptr)
{
}



SRHRecombination::~SRHRecombination(void)
{
  delete _tat;
  delete _profile;
  destroy(_dos);
}



void
SRHRecombination::prepare_submodels(void)
{
  if (get_options().has_submodel("density_of_states"))
  {
    ModelOptions::submodel_iterator it(get_options().submodels_begin("density_of_states"));
    _dos = DensityOfStates::create(it->second);
    add_submodel("dos", _dos);
  }
}



void
SRHRecombination::read_trap_energy(const Database& db)
{
  if (has_parameter("Et") && !has_parameter("Etrap"))
  {
    db.read_option("Etrap", _E_t);
    read_option("Et", _E_t);
  }
  else
    read_option("Etrap", _E_t, db);
}


void
SRHRecombination::read_bulk_parameters(const Database& db)
{
  read_trap_energy(db);

  const auto read_pair = [&](const char* name, double fallback)
  {
    std::vector<double> pair(2, fallback);
    read_const_option(name, pair, db);
    if (pair.size() != 2)
      throw InitFailedException(std::string("SRH coefficient '") + name +
          "' requires an electron/hole pair");
    return pair;
  };

  const auto alpha = read_pair("Talpha", 0.0);
  _Talpha_e = alpha[0];
  _Talpha_h = alpha[1];
  const auto coeff = read_pair("Tcoeff", 0.0);
  _Tcoeff_e = coeff[0];
  _Tcoeff_h = coeff[1];

  // Alloy lifetimes have already been mixed from the initialized constituents.
  if (!get_material()->is_alloy())
  {
    const auto minimum = read_pair("taumin", 1e-12);
    const auto maximum = read_pair("taumax", 1e-9);
    const auto reference = read_pair("Nref", 1e16);
    const auto gamma = read_pair("gamma", 2.0);
    const double doping = get_material()->get_total_doping_density();
    _tau_n = minimum[0] + (maximum[0] - minimum[0]) /
        (1.0 + std::pow(doping / reference[0], gamma[0]));
    _tau_p = minimum[1] + (maximum[1] - minimum[1]) /
        (1.0 + std::pow(doping / reference[1], gamma[1]));
  }

  db.read_option("tau_n", _tau_n);
  db.read_option("tau_p", _tau_p);
}




void
SRHRecombination::do_init(void)
{
  RecombinationModelInterface::do_init();

  if (get_carrier_names().size() != 2)
    throw InitFailedException("SRH recombination model needs exactly "
        "two recombining carriers");

  bool trap = false;
  read_const_option("trap", trap);
  if (get_owner()->get_type() != PhysicalObject::BOUNDARY)
  {
    const auto db = get_bulk_database(trap ? "recombination/trap" : "recombination/SRH");
    read_bulk_parameters(db);
  }

  if (trap)
  {
    if (get_options().has_submodel("profile"))
    {
      _profile = ExternalProfile::create(
          get_options().submodels_begin("profile")->second);
      _density = 1.0;
    }

    read_option("sigma_n", _sigma_n);
    read_option("sigma_p", _sigma_p);
    read_option("Nt", _density);

    _trap = true;
  }


  get_parameter("tau", _tau_n);
  get_parameter("tau", _tau_p);
  read_option("tau_n", _tau_n);
  read_option("tau_p", _tau_p);

  std::string tmp("m");
  tmp[0] = _energy_reference;
  tmp =  get_option("reference", tmp);
  _energy_reference = tmp[0];

  ModelOptions::submodel_iterator it(get_options().submodels_begin("trap_assisted_tunneling"));
  if (get_option("trap_assisted_tunneling", false) ||
      it != get_options().submodels_end("trap_assisted_tunneling"))
  {
    _tat = new TrapAssisted();

    if (it != get_options().submodels_end("trap_assisted_tunneling"))
      _tat->m_trap = it->second.get_option("tunneling_mass", _tat->m_trap);
  }
}



void
SRHRecombination::do_init_interface(const Material* comp_A,
    const Material* comp_B)
{
  const auto db = get_database_section("recombination/surface_rec");
  read_trap_energy(db);

  std::vector<double> velocity(2, 1e7);
  // Keep the scalar runtime form as well as a shared value or carrier pair.
  std::string specified;
  if (has_parameter("rec_velocity"))
    read_const_option("rec_velocity", specified);
  const bool bound = VariableValue::check_string(specified);
  if (bound)
    db.read_option("rec_velocity", velocity);
  else
    read_const_option("rec_velocity", velocity, db);
  if (velocity.size() == 1)
    velocity.push_back(velocity.front());
  if (velocity.size() != 2)
    throw InitFailedException("rec_velocity requires one value or an electron/hole pair");
  _tau_n = 1.0 / velocity[0];
  _tau_p = 1.0 / velocity[1];

  if (bound)
  {
    get_parameter("rec_velocity", _tau_n, true, new Invert());
    get_parameter("rec_velocity", _tau_p, true, new Invert());
  }
  get_parameter("rec_velocity_n", _tau_n, true, new Invert());
  get_parameter("rec_velocity_p", _tau_p, true, new Invert());

  do_init();

}


double
SRHRecombination::get_trap_level(void)
{
  double ref;
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();
  // we use a naming scheme corresponding to the 'normal' SRH in a
  // CB / VB semiconductor
  const ID id1 = this->get_carrier_ids()[0];
  const ID id2 = this->get_carrier_ids()[1];
  double Ec = dd.get_carrier_properties(id1)->get_band_edge();
  double Ev = dd.get_carrier_properties(id2)->get_band_edge();
  switch (_energy_reference)
  {
    case 'v':
    case '2':
      ref = Ev + _E_t;
      break;

    case 'm':
      ref = 0.5 * (Ev + Ec) + _E_t;
      break;

    default:
      ref = Ec - _E_t;
      break;
  }

  return ref;
}


void
SRHRecombination::calculate_rate_and_derivatives(std::vector<double>& R, std::vector<std::vector<double>>& dPotentials)
{
  const ID id1 = this->get_carrier_ids()[0];
  const ID id2 = this->get_carrier_ids()[1];

  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();
  double Efn = -dd.get_q_fermi_potential(id1);
  double Efp = -dd.get_q_fermi_potential(id2);
  double kT = dd.get_lattice_temperature();

  double n  = dd.get_q_density(id1);
  double p  = dd.get_q_density(id2);
  double dn  = dd.get_q_density_derivative(id1);
  double dp  = dd.get_q_density_derivative(id2);
  double qn = dd.get_carrier_properties(id1)->get_charge();
  double qp = dd.get_carrier_properties(id2)->get_charge();

  double Et = get_trap_level();

  double dens = _density;
  if (_profile != nullptr)
    dens *= _profile->get_data(dd.get_element(), dd.get_coordinates());

  //double E01 = dd.get_carrier_properties(id1)->get_band_edge();
  //double E02 = dd.get_carrier_properties(id2)->get_band_edge();

  double exponential = exp((Efp - Efn) / kT);
  double stat_fac = 1.0 - exponential;

  double tau_n = _tau_n;
  double tau_p = _tau_p;
  if (_trap)
  {
    dens = max(dens, 1e-32);
    tau_n = 1.0 / (dens * _sigma_n * dd.get_carrier_properties(id1)->get_thermal_velocity(kT));
    tau_p = 1.0 / (dens * _sigma_p * dd.get_carrier_properties(id1)->get_thermal_velocity(kT));
  }
  else
  {
    tau_n *= std::pow(kT / T0, _Talpha_e) * std::exp(_Tcoeff_e * (kT / T0 - 1));
    tau_p *= std::pow(kT / T0, _Talpha_h) * std::exp(_Tcoeff_h * (kT / T0 - 1));
  }

  if (_tat != NULL)
  {
    // definition of integration limit
    double Ec = dd.get_carrier_properties(id1)->get_band_edge();
    double mu_n = Efn + dd.get_electric_potential();
    double dE_n = 0;
    if (mu_n <= Ec)
    {
      if (mu_n >= Et)
        dE_n = Ec - mu_n;
      else
        dE_n = Ec - Et;
    }
    double gamman = _tat->get_gamma(dd.get_electric_field().norm() * 100, kT, dE_n);
    gamman = 1.0 / (gamman + 1);
    tau_n *= gamman;

    double Ev = dd.get_carrier_properties(id2)->get_band_edge();
    double mu_p = Efp + dd.get_electric_potential();
    double dE_p = 0;
    if (mu_p >= Ev)
    {
      if (mu_p <= Et)
        dE_p = mu_p - Ev;
      else
        dE_p = Et- Ev;
    }
    double gammap = _tat->get_gamma(dd.get_electric_field().norm() * 100, kT, dE_p);
    gammap = 1.0 / (gammap + 1);
    tau_p *= gammap;
  }


  double kT_e = kT;
  double kT_h = kT;
  double arg_e = get_trap_level() - Efn - dd.get_electric_potential();
  double arg_h = get_trap_level() - Efp - dd.get_electric_potential();

    std::pair<double, double> occ_e(Distributions::fermi_dirac(-arg_e, kT_e));
    double f_e = occ_e.first;
    double deriv_e = occ_e.second;

    std::pair<double, double> occ_h(Distributions::fermi_dirac(-arg_h, kT_h));
    double f_h = occ_h.first;
    double deriv_h = occ_h.second;

  double gc = (1.0 - f_e) / f_e;
  double gv = f_h / (1.0 - f_h);
  double deriv_gc = -deriv_e / (f_e * f_e);
  double deriv_gv =  deriv_h / ((1 - f_h) * (1 - f_h));

  //if (arg_e / kT_e > 20)
  {
    gc = exp(arg_e / kT_e);
    deriv_gc = -gc / kT_e;
  }
  //if (arg_h / kT_h < -20)
  {
    gv = exp(-arg_h / kT_h);
    deriv_gv = gv / kT_h;
  }




  double a = 1 + gc;
  double b = 1 + gv;

  //a = 1 + exp((Et - Efn) / T);
  //b = 1 + exp((Efp - Et) / T);


  double denom = tau_p * n * a + tau_n * p * b;
  double nom = n * p * stat_fac;

  double rec = nom / denom;
  R[id1] = rec;
  R[id2] = rec;



  long double denom2 = denom * denom;

  long double dRedn = (p * stat_fac - rec * tau_p * a) / denom;
  long double dRedp = (n * stat_fac - rec * tau_n * b) / denom;


  long double dRedEfn = n * deriv_gc * (p * gv + tau_p * rec) / denom;
  long double dRedEfp = p * deriv_gv * (n * gc + tau_n * rec) / denom;



  double dR1 = -dRedn*dn + dRedEfn;
  double dR2 = -dRedp*dp + dRedEfp;

  double dR0 = dRedn*dn + dRedp*dp;

  


  dPotentials[id1][id1] = dR1;
  dPotentials[id1][id2] = dR2;
  dPotentials[id2][id1] = dR1;
  dPotentials[id2][id2] = dR2;
  dPotentials[id1][dd.n_known_carriers()] = dR0;
  dPotentials[id2][dd.n_known_carriers()] = dR0;
}

/*
void
SRHRecombination::get_net_recombination_rates(double& recomb_e,
    double& recomb_h)
{
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  double Efn  = -dd.get_electron_electro_chemical_potential();
  double Efp  = -dd.get_hole_electro_chemical_potential();
  double n  = dd.get_electron_density();
  double p  = dd.get_hole_density();
  double T = dd.get_lattice_temperature();

  double Et = get_trap_level();

  double dens = _density;
  if (_profile != nullptr)
    dens *= _profile->get_data(dd.get_element(), dd.get_coordinates());

  double tau_n = _tau_n;
  double tau_p = _tau_p;
  if (_trap)
  {
    dens = max(dens, 1e-32);
    tau_n = 1.0 / (dens * _sigma_n * dd.get_conduction_band().get_thermal_velocity(T));
    tau_p = 1.0 / (dens * _sigma_p * dd.get_valence_band().get_thermal_velocity(T));
  }
  else
  {
    tau_n *= std::pow(T / T0, _Talpha_e) * std::exp(_Tcoeff_e * (T / T0 - 1));
    tau_p *= std::pow(T / T0, _Talpha_h) * std::exp(_Tcoeff_h * (T / T0 - 1));
  }

  if (_tat != NULL)
  {
    // definition of integration limit
    double Ec = dd.get_conduction_band_edge();
    double Efn = -dd.get_electron_electro_chemical_potential() + dd.get_electric_potential();
    double dE_n = 0;
    if (Efn <= Ec)
    {
      if (Efn >= Et)
        dE_n = Ec - Efn;
      else
        dE_n = Ec - Et;
    }
    double gamman = _tat->get_gamma(dd.get_electric_field().size() * 100, T, dE_n);
    gamman = 1.0 / (gamman + 1);
    tau_n *= gamman;

    double Ev = dd.get_valence_band_edge();
    double Efp = -dd.get_hole_electro_chemical_potential() + dd.get_electric_potential();
    double dE_p = 0;
    if (Efp >= Ev)
    {
      if (Efp <= Et)
        dE_p = Efp - Ev;
      else
        dE_p = Et- Ev;
    }
    double gammap = _tat->get_gamma(dd.get_electric_field().size() * 100, T, dE_p);
    gammap = 1.0 / (gammap + 1);
    tau_p *= gammap;
    //std::cerr << gamman << " "  << gammap << std::endl;
  }

  // TODO should take carrier temperatures
  double kT_e = T;
  double kT_h = T;
  double arg_e = get_trap_level() - Efn - dd.get_electric_potential();
  double arg_h = get_trap_level() - Efp - dd.get_electric_potential();
  double f_e, f_h;

  // get the occupations
  if (_dos == NULL)
  {
    std::pair<double, double> occ_e(Distributions::fermi_dirac(-arg_e, kT_e));
    f_e = occ_e.first;
    //deriv_e = occ_e.second;

    std::pair<double, double> occ_h(Distributions::fermi_dirac(-arg_h, kT_h));
    f_h = occ_h.first;
    //deriv_h = occ_h.second;
  }
  else
  {
    std::pair<double, double> occ_h(_dos->get_occupied_density_and_derivative(Efp, dd.get_electric_potential() - get_trap_level(), kT_h));
    f_h = occ_h.first;
    //f_h = _dos->get_occupied_density(-arg_h, kT_h);
    //deriv_h = _dos->get_occupied_density_derivative(-arg_h, kT_h);

    std::pair<double, double> occ_e(_dos->get_occupied_density_and_derivative(Efn, dd.get_electric_potential() - get_trap_level(), kT_e));
    f_e = occ_e.first;
    //f_e = _dos->get_occupied_density(-arg_e, kT_e);
    //deriv_e = _dos->get_occupied_density_derivative(-arg_e, kT_e);
  }

  double gc = (1.0 - f_e) / f_e;
  double gv = f_h / (1.0 - f_h);

  //if (arg_e / kT_e > 50)
    gc = exp(arg_e / kT_e);
  //if (arg_e / kT_e < -50)
    gv = exp(-arg_h / kT_h);



  double a = 1 + gc;
  double b = 1 + gv;
  double c = 1 - gc*gv;

  //a = 1 + exp((Et - Efn) / T);
  //b = 1 + exp((Efp - Et) / T);
  c = 1 - exp((Efp - Efn) / T);


  double denom = tau_p * n * a + tau_n * p * b + tau_n * tau_p * (_gen_VT + _gen_TC);
  double nom = n * p * c - (tau_p * n * gc * _gen_VT +
      tau_n * p * gv * _gen_TC + tau_n * tau_p * _gen_VT * _gen_TC);

  recomb_e = nom / denom;
  recomb_h = recomb_e;

}



void
SRHRecombination::get_net_recombination_rate_derivatives(
    std::vector<double>& recomb_e, std::vector<double>& recomb_h)
{
  const DriftDiffusionProperties& dd = get_driftdiffusionproperties();

  double Efn  = -dd.get_electron_electro_chemical_potential();
  double Efp  = -dd.get_hole_electro_chemical_potential();
  double n  = dd.get_electron_density();
  double p  = dd.get_hole_density();
  double T = dd.get_lattice_temperature();

  double Et = get_trap_level();
  double f = std::exp((Et - dd.get_equilibrium_fermi_level()) / T);

  double dens = _density;
  if (_profile != nullptr)
    dens *= _profile->get_data(dd.get_element(), dd.get_coordinates());

  double tau_n = _tau_n;
  double tau_p = _tau_p;
  if (_trap)
  {
    dens = max(dens, 1e-32);
    tau_n = 1.0 / (dens * _sigma_n * dd.get_conduction_band().get_thermal_velocity(T));
    tau_p = 1.0 / (dens * _sigma_p * dd.get_valence_band().get_thermal_velocity(T));
  }
  else
  {
    tau_n *= std::pow(T / T0, _Talpha_e) * std::exp(_Tcoeff_e * (T / T0 - 1));
    tau_p *= std::pow(T / T0, _Talpha_h) * std::exp(_Tcoeff_h * (T / T0 - 1));
  }

  if (_tat != NULL)
  {
    // definition of integration limit
    double Ec = dd.get_conduction_band_edge();
    double Efn = -dd.get_electron_electro_chemical_potential() + dd.get_electric_potential();
    double dE_n = 0;
    if (Efn <= Ec)
    {
      if (Efn >= Et)
        dE_n = Ec - Efn;
      else
        dE_n = Ec - Et;
    }
    double gamman = _tat->get_gamma(dd.get_electric_field().size() * 100, T, dE_n);
    gamman = 1.0 / (gamman + 1);
    tau_n *= gamman;

    double Ev = dd.get_valence_band_edge();
    double Efp = -dd.get_hole_electro_chemical_potential() + dd.get_electric_potential();
    double dE_p = 0;
    if (Efp >= Ev)
    {
      if (Efp <= Et)
        dE_p = Efp - Ev;
      else
        dE_p = Et - Ev;
    }
    double gammap = _tat->get_gamma(dd.get_electric_field().size() * 100, T, dE_p);
    gammap = 1.0 / (gammap + 1);
    tau_p *= gammap;
  }


  // TODO should take carrier temperatures
  double kT_e = T;
  double kT_h = T;
  double arg_e = get_trap_level() - Efn - dd.get_electric_potential();
  double arg_h = get_trap_level() - Efp - dd.get_electric_potential();
  double f_e, f_h;
  double deriv_e, deriv_h;

  //if (a < 0) a = p / denom;
  //if (b < 0) b = n / denom;
  // get the occupations
  if (_dos == NULL)
  {
    std::pair<double, double> occ_e(Distributions::fermi_dirac(-arg_e, kT_e));
    f_e = occ_e.first;
    deriv_e = occ_e.second;

    std::pair<double, double> occ_h(Distributions::fermi_dirac(-arg_h, kT_h));
    f_h = occ_h.first;
    deriv_h = occ_h.second;
  }
  else
  {
    std::pair<double, double> occ_h(_dos->get_occupied_density_and_derivative(Efp, dd.get_electric_potential() - get_trap_level(), kT_h));
    f_h = occ_h.first;
    deriv_h = occ_h.second;

    //f_h = _dos->get_occupied_density(-arg_h, kT_h);
    //deriv_h = _dos->get_occupied_density_derivative(-arg_h, kT_h);

    std::pair<double, double> occ_e(_dos->get_occupied_density_and_derivative(Efn, dd.get_electric_potential() - get_trap_level(), kT_e));
    f_e = occ_e.first;
    deriv_e = occ_e.second;
    //f_e = _dos->get_occupied_density(-arg_e, kT_e);
    //deriv_e = _dos->get_occupied_density_derivative(-arg_e, kT_e);
  }

  long double gc = (1.0 - f_e) / f_e;
  long double gv = f_h / (1.0 - f_h);
  long double deriv_gc = -deriv_e / (f_e * f_e);
  long double deriv_gv =  deriv_h / ((1 - f_h) * (1 - f_h));

  //if (arg_e / kT_e > 50)
  {
    gc = exp(arg_e / kT_e);
    deriv_gc = -gc / kT_e;
  }
  //if (arg_h / kT_h < -50)
  {
    gv = exp(-arg_h / kT_h);
    deriv_gv = gv / kT_h;
  }

  long double a = 1 + gc;
  long double b = 1 + gv;
  long double c = 1 - gc*gv;

  //a = 1 + exp((Et - Efn) / T);
  //b = 1 + exp((Efp - Et) / T);
  c = 1 - exp((Efp - Efn) / T);

  long double nom = n * p * c - (tau_p * n * gc * _gen_VT +
      tau_n * p * gv * _gen_TC + tau_n * tau_p * _gen_VT * _gen_TC);

  long double denom = tau_p * n * a + tau_n * p * b + tau_n * tau_p * (_gen_VT + _gen_TC);
  long double denom2 = denom * denom;

  long double r_e = nom / denom;
  long double r_h = r_e;

  long double dRedn = (p * c - tau_p * gc * _gen_VT - r_e * tau_p * a) / denom;
  long double dRedp = (n * c - tau_n * gv * _gen_TC - r_e * tau_n * b) / denom;


  long double dRedEfn = n * deriv_gc * (p * gv + tau_p * (_gen_VT + r_e)) / denom;
  long double dRedEfp = p * deriv_gv * (n * gc + tau_n * (_gen_TC + r_e)) / denom;


  recomb_e[0] = recomb_h[0] = dRedn;
  recomb_e[1] = recomb_h[1] = dRedp;
  recomb_e[2] = recomb_h[2] = dRedEfn;
  recomb_e[3] = recomb_h[3] = dRedEfp;
}
*/

void
SRHRecombination::do_init_alloy(const PhysicalModel* comp_A,
    const PhysicalModel* comp_B, double xa)
{
  const SRHRecombination* scA =
    dynamic_cast<const SRHRecombination*>(comp_A);
  const SRHRecombination* scB =
    dynamic_cast<const SRHRecombination*>(comp_B);

  _tau_n = alloy(scA->_tau_n, scB->_tau_n, xa);
  _tau_p = alloy(scA->_tau_p, scB->_tau_p, xa);
}

