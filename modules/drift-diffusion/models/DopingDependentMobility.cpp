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
 * \file DopingDependentMobility.C
 * \brief tiberCAD driftdiffusion module implementation.
 *
 * \note This file is part of module driftdiffusion.
 */


#include "DopingDependentMobility.h"
#include "DriftDiffusionProperties.h"

#include "tibercad/physics/Material.h"
#include "tibercad/io/Database.h"

#include "tibercad/module/TiberModule.h"





void
DopingDependentMobility::prepare_submodels(void)
{
  const auto db = get_database_section("mobility/doping_dependent");
  read_const_option("mobility_formula", formula_, db, true);

  if (formula_ == 1)
  {
    ModelOptions opts;
    opts.set_option("type", "constant");
    std::string particle = "electron";
    read_const_option("particle", particle);
    opts.set_option("particle", particle);

    const_mob_ = MobilityModelInterface::create("constant", get_material(), opts);
    if (const_mob_ == NULL)
    {
      std::string msg("DopingDependentMobility: Could not ");
      msg += "create constant mobility model needed for formula of Masetti.";
      throw InitFailedException(msg);
    }

    add_submodel("const_mobility", const_mob_);
  }
}



void
DopingDependentMobility::do_init(void)
{
  const auto db = get_database_section("mobility/doping_dependent");
  const auto carrier = get_carrier_type() == 'e' ? 0 : 1;
  const auto coefficient = [&](const char* name, double fallback = 0.0, bool required = false)
  {
    read_const_option(name, fallback, db, carrier, required);
    return fallback;
  };

  if (formula_ == 1)
  {
    // Masetti
    mumin_ = coefficient("mumin1");
    am_ = coefficient("mumin2");
    mud_ = coefficient("mu1");
    ad_ = coefficient("Cr", 1.0);
    N0_ = coefficient("Cs");
    an_ = coefficient("alpha");
    a_ = coefficient("beta");
    aa_ = coefficient("Pc");
  }
  else
  {
    // Arora
    mumin_ = coefficient("mumin", 0.0, true);
    am_ = coefficient("am");
    mud_ = coefficient("mud");
    ad_ = coefficient("ad");
    N0_ = coefficient("N0", 1.0);
    an_ = coefficient("aN");
    a_ = coefficient("A");
    aa_ = coefficient("aA");
  }
}



double
DopingDependentMobility::get_mobility(void)
{
  double mu;
  double T = get_driftdiffusionproperties().get_lattice_temperature() / T0;
  double N = get_material()->get_total_doping_density();

  if (formula_ == 1)
  {
    assert(const_mob_ != NULL);
    double mu_const = const_mob_->get_mobility();
    double mumin1 = mumin_;
    double Pc = aa_;
    double mumin2 = am_;
    double Cr = ad_;
    double alpha = an_;
    double mu1 = mud_;
    double Cs = N0_;
    double beta = a_;

    N = (N > 1.0) ? N : 1.0;
    // Model of Masetti et al.
    mu = mumin1 * std::exp(-Pc / N);
    mu += (mu_const - mumin2) / (1.0 + std::pow(N / Cr, alpha));
    mu -= mu1 / (1.0 + std::pow(Cs / N, beta));
  }
  else
  {
    // Model of Arora et al.
    double muminA = mumin_ * std::pow(T, am_);
    double mudA = mud_ * std::pow(T, ad_);
    double N00 = N0_ * std::pow(T, an_);
    double aa = a_ * std::pow(T, aa_);
    mu = muminA + mudA / (1.0 + std::pow(N / N00, aa));
  }
  return mu;
}



void
DopingDependentMobility::get_mobility_derivatives(std::vector<double>& dm)
{
  dm[0] = dm[1] = dm[2] = 0.0;
}

void
DopingDependentMobility::get_derivative_grad_potential(libMesh::RealGradient& dm)
{
  dm.zero();
}

void
DopingDependentMobility::get_derivative_grad_fermi(libMesh::RealGradient& dm)
{
  dm.zero();
}


