/*
 * This file is part of the tiberCAD module kpm.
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
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file KpmObservables.cpp
 * \brief Reconstruction of observables from KPM moments.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "Kpm.h"
#include "KpmLdos.h"
#include "KpmOptions.h"
#include "KpmTiming.h"
#include "tibercad/atomistic/AtomisticStructure.h"
#include "tibercad/base/Device.h"
#include "tibercad/base/InitFailedException.h"
#include "tibercad/base/SolveFailedException.h"
#include "tibercad/module/SimulationEnvironment.h"
#include "tibercad/physics/schroedinger/EigenvalueProblem.h"
#include "tibercad/io/Messages.h"
#include "libmesh/elem.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#include <utility>

namespace
{
constexpr double kb_ev = 8.617333262145e-5;
constexpr double ev_j = 1.602176634e-19;
constexpr double electron_charge = 1.602176634e-19;

std::ofstream observable_file(const std::string& path)
{
  std::ofstream out(path);
  if (!out) throw SolveFailedException("Cannot write " + path);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out << std::setprecision(16);
  return out;
}

// Strict selection for named groups: no silent misspelling or truncated range.
// Common LDOS.atom_list retains its existing warning-based selection policy.
std::set<std::size_t> group_atoms(const std::vector<Atom>& atoms,const std::vector<std::string>& entries)
{
  std::set<std::size_t> selected;
  for (const auto& entry : entries)
  {
    if (entry == "all")
    {
      for (std::size_t i=0; i<atoms.size(); ++i) selected.insert(i);
    }
    else if (!entry.empty() && entry.front()>='0' && entry.front()<='9')
    {
      const auto colon = entry.find(':');
      const auto index = [&](const std::string& token)
      {
        if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos)
          throw InitFailedException("Invalid PDOS atom range '" + entry + "'.");
        std::size_t used = 0;
        unsigned long long value = 0;
        try { value = std::stoull(token,&used); }
        catch (...) { throw InitFailedException("Invalid PDOS atom index '" + entry + "'."); }
        if (used != token.size() || value == 0 || value>atoms.size())
          throw InitFailedException("PDOS atom index outside the structure: " + entry);
        return static_cast<std::size_t>(value-1);
      };
      const auto first = index(entry.substr(0,colon));
      const auto last = colon == std::string::npos ? first : index(entry.substr(colon+1));
      if (last<first) throw InitFailedException("Reversed PDOS atom range: " + entry);
      for (auto i=first; i<=last; ++i) selected.insert(i);
    }
    else
    {
      bool found = false;
      for (std::size_t i=0; i<atoms.size(); ++i)
        if (atoms[i].get_specie().get_string() == entry) { selected.insert(i); found=true; }
      if (!found) throw InitFailedException("Unknown PDOS element selector '" + entry + "'.");
    }
  }
  return selected;
}

void functional_header(std::ostream& out,int orders,double max_sigma)
{
  out << "# Full-spectrum Jackson moment integrals; independent of DOS.energy_window and output grid\n"
      << "# All represented spin-orbitals counted once; no extra spin factor\n"
      << "# num_moments " << orders << " maximum_central_Jackson_width_eV " << max_sigma << "\n"
      << "# Finite spectral resolution is not physical temperature; small populations/response may contain Jackson tails\n";
}
}

void Kpm::init_observables()
{
  // Reject ambiguous singleton blocks even when a related output is inactive.
  const auto* occupation = kpm::option_block(get_options(),"Occupation");
  const auto* charge = kpm::option_block(get_options(),"Charge");
  kpm::option_block(get_options(),"PDOS");
  const auto* green=kpm::option_block(get_options(),"GreenFunction");
  if (_plot_greens || _plot_local_greens)
  {
    if (!green || !green->find_option("eta"))
      throw InitFailedException("Green-function output requires GreenFunction.eta in eV.");
    _green_eta=green->get_option("eta",0.0);
    _green_tolerance=green->get_option("tolerance",1e-6);
    if (!std::isfinite(_green_eta) || _green_eta<=0 ||
        !std::isfinite(_green_tolerance) || _green_tolerance<=0 || _green_tolerance>=1)
      throw InitFailedException("GreenFunction requires eta>0 and tolerance in (0,1).");
    if (_lanczos_steps)
      throw InitFailedException("Green-function tail bounds require Solver.spectral_bounds = gershgorin.");
    if (_num_moments>65536)
      throw InitFailedException("Green-function moment reconstruction currently supports at most 65536 moments.");
  }
  if (!(population_outputs() || _plot_thermodynamics)) return;
  if (!occupation || !occupation->find_option("fermi_energy"))
    throw InitFailedException("KPM populations/thermodynamics require Occupation.fermi_energy (finite eV values).");
  std::vector<double> mu, temperatures{300.0};
  occupation->get_option("fermi_energy",mu);
  if (occupation->find_option("temperature"))
  {
    temperatures.clear();
    occupation->get_option("temperature",temperatures);
  }
  if (mu.empty() || temperatures.empty() ||
      std::any_of(mu.begin(),mu.end(),[](double x){return !std::isfinite(x);}) ||
      std::any_of(temperatures.begin(),temperatures.end(),[](double x){return !std::isfinite(x) || x<0;}))
    throw InitFailedException("Occupation requires finite Fermi energies and nonnegative temperatures.");
  // Bound coefficient banks, not the number of atoms (population tables map to disk).
  if (_num_moments>65536)
    throw InitFailedException("KPM moment integrals currently support at most 65536 moments.");
  const auto max_cases = std::min<std::size_t>(256,(64u*1024u*1024u)/sizeof(double)/4/_num_moments);
  if (temperatures.size()>max_cases || mu.size()>max_cases/temperatures.size())
    throw InitFailedException("Occupation sweep exceeds the 64 MiB coefficient-bank budget or 256-case limit.");
  _occupation_points.clear();
  for (double temperature : temperatures)
    for (double energy : mu) _occupation_points.push_back({energy,temperature});
  _charge_reference.clear();
  if (_plot_charge)
  {
    if (!charge) throw InitFailedException("atomic_charge requires a Charge block with named Reference blocks.");
    for (auto it=charge->submodels_begin("Reference"); it!=charge->submodels_end("Reference"); ++it)
    {
      const auto& input=it->second;
      const auto name=input.get_name();
      const double value=input.get_option("electrons",std::numeric_limits<double>::quiet_NaN());
      if (name.empty() || !std::isfinite(value) || value<0 ||
          !_charge_reference.emplace(name,value).second)
        throw InitFailedException("Charge.Reference needs a unique element name and finite electrons >= 0.");
    }
    if (_charge_reference.empty()) throw InitFailedException("No Charge.Reference electron counts supplied.");
  }
}

void Kpm::prepare_local_groups()
{
  const auto& atoms=_hamiltonian->get_atomistic_structure()->get_structure_atoms();
  if (_plot_charge)
    for (auto index : _ldos_atoms)
      if (_charge_reference.find(atoms[index].get_specie().get_string()) == _charge_reference.end())
        throw InitFailedException("Missing Charge.Reference for selected element " + atoms[index].get_specie().get_string());
  _local_groups.clear();
  if (!(_plot_pdos || _plot_ldos_statistics)) return;
  const auto* input=kpm::option_block(get_options(),"PDOS");
  std::set<std::string> names;
  const auto add=[&](const std::string& name,std::vector<std::size_t> columns)
  {
    if (name.empty() || name.find_first_of("\r\n\t")!=std::string::npos || !names.insert(name).second)
      throw InitFailedException("PDOS groups require distinct nonempty names without control characters.");
    if (columns.empty()) throw InitFailedException("PDOS group '" + name + "' has no atoms in LDOS.atom_list.");
    _local_groups.push_back({name,std::move(columns)});
  };
  if (input && input->has_submodel("Group"))
  {
    if (input->find_option("group_by")) throw InitFailedException("Use PDOS.group_by OR named Group blocks.");
    for (auto it=input->submodels_begin("Group"); it!=input->submodels_end("Group"); ++it)
    {
      const auto& group=it->second;
      std::vector<std::string> entries{"all"};
      if (group.find_option("atom_list")) { entries.clear();group.get_option("atom_list",entries); }
      const auto selection=group_atoms(atoms,entries);
      std::set<ID> regions;
      const bool regional=group.find_option("regions");
      if (regional)
      {
        if (!_hamiltonian->has_environment())
          throw InitFailedException("PDOS regional groups require a device environment.");
        std::vector<std::string> selectors;group.get_option("regions",selectors);
        for (const auto& selector : selectors)
        {
          std::set<ID> ids;
          _hamiltonian->get_environment().get_device().extract_physical_regions(selector,ids);
          if (ids.empty()) throw InitFailedException("Unknown/empty PDOS region '" + selector + "'.");
          regions.insert(ids.begin(),ids.end());
        }
      }
      std::vector<std::size_t> columns;
      for (std::size_t col=0; col<_ldos_atoms.size(); ++col)
      {
        const auto index=_ldos_atoms[col];
        const auto* element=atoms[index].get_elem();
        if (selection.count(index) && (!regional || (element && regions.count(element->subdomain_id()))))
          columns.push_back(col);
      }
      add(group.get_name(),std::move(columns));
    }
  }
  else
  {
    const auto grouping=input ? input->get_option("group_by",std::string("element")) : std::string("element");
    if (grouping!="element" && grouping!="region" && grouping!="all")
      throw InitFailedException("PDOS.group_by must be element, region or all.");
    if (grouping=="region" && !_hamiltonian->has_environment())
      throw InitFailedException("PDOS.group_by = region requires a device environment.");
    std::map<std::string,std::vector<std::size_t>> groups;
    for (std::size_t col=0; col<_ldos_atoms.size(); ++col)
    {
      const auto& atom=atoms[_ldos_atoms[col]];
      std::string name=grouping=="all" ? "all" : atom.get_specie().get_string();
      if (grouping=="region")
      {
        const auto* element=atom.get_elem();
        name=element ? _hamiltonian->get_environment().get_device().get_region_name(element->subdomain_id()) : "unassigned";
        if (element && name.empty()) name="region_"+std::to_string(element->subdomain_id());
      }
      groups[name].push_back(col);
    }
    for (auto& group : groups) add(group.first,std::move(group.second));
  }
}

void Kpm::write_thermodynamics(const std::vector<KPoint>& points,const MomentCache& samples)
{
  kpm::PhaseTimer timer(kpm::Reconstruction);
  std::vector<std::array<long double,4>> totals(_occupation_points.size());
  long double weight_sum=0;
  double max_sigma=0;
  for (const auto& k : points)
  {
    if (!std::isfinite(k.weight) || k.weight<0) throw SolveFailedException("Invalid thermodynamics k weight.");
    weight_sum+=k.weight;
    const auto& sample=*samples.at(k.cartesian);
    max_sigma=std::max(max_sigma,kpm::occupation_detail::pi*sample.half_width/_num_moments);
    const auto functions=kpm::moment_functionals(_num_moments,sample.center,sample.half_width,_occupation_points);
    for (std::size_t q=0; q<functions.size(); ++q)
    {
      const auto value=functions[q].evaluate(sample.moments.data());
      const std::array<double,4> row{value.population,value.band_energy,value.entropy,value.susceptibility};
      for (int field=0; field<4; ++field) totals[q][field]+=static_cast<long double>(k.weight)*row[field];
    }
  }
  if (!(weight_sum>0) || !std::isfinite(weight_sum)) throw SolveFailedException("Empty thermodynamics quadrature.");
  const auto path=get_output_directory()+"/kpm_thermodynamics.dat";
  auto out=observable_file(path);
  functional_header(out,_num_moments,max_sigma);
  out << "# Per simulation cell; H fixed. U_band/F/Omega omit ionic/repulsive/double-counting energies\n"
      << "# S in eV/K; chi=dN/dmu in 1/eV; Cq=e^2*chi/(J per eV) in F per cell, excluding geometry/screening\n"
      << "# columns: mu_eV T_K N U_band_eV S_eV_per_K F_eV Omega_eV chi_per_eV Cq_F\n";
  for (std::size_t q=0; q<totals.size(); ++q)
  {
    const auto& point=_occupation_points[q];
    const long double n=totals[q][0]/weight_sum, energy=totals[q][1]/weight_sum;
    const long double entropy=kb_ev*totals[q][2]/weight_sum;
    const long double free=energy-point.temperature*entropy, omega=free-point.mu*n;
    const long double chi=totals[q][3]/weight_sum, capacitance=electron_charge*electron_charge/ev_j*chi;
    out<<point.mu<<' '<<point.temperature<<' '<<n<<' '<<energy<<' '<<entropy<<' '<<free<<' '
        <<omega<<' '<<chi<<' '<<capacitance<<'\n';
  }
  out.close();
  Messages::info("KPM electronic thermodynamics written to "+path+" (full-spectrum Jackson integrals; not total material energies).");
}


void Kpm::write_greens_function(const std::vector<KPoint>& points,const MomentCache& samples,
    const std::vector<double>& energies)
{
  kpm::PhaseTimer timer(kpm::Reconstruction);
  long double weight_sum=0;
  for (const auto& k : points)
  {
    if (!std::isfinite(k.weight) || k.weight<0) throw SolveFailedException("Invalid Green-function k weight.");
    weight_sum+=k.weight;
  }
  if (!(weight_sum>0) || !std::isfinite(weight_sum)) throw SolveFailedException("Empty Green-function quadrature.");
  const auto path=get_output_directory()+"/kpm_greens_function.dat";
  auto out=observable_file(path);
  out<<"# Trace per simulation cell of (E+i*eta-H)^-1; no Jackson damping\n"
      <<"# eta_eV "<<_green_eta<<" tolerance "<<_green_tolerance<<" num_moments "<<_num_moments<<"\n"
      <<"# tail_bound includes Chebyshev truncation only, not stochastic trace or floating-point errors\n"
      <<"# columns: E_eV ReG_per_eV ImG_per_eV rho_states_per_eV tail_bound_per_eV\n";
  for (double energy : energies)
  {
    std::complex<long double> total{};
    long double bound=0;
    for (const auto& k : points)
    {
      const auto& sample=*samples.at(k.cartesian);
      const kpm::ResolventFunctional function(_num_moments,sample.center,sample.half_width,
          energy,_green_eta,_green_tolerance);
      total+=static_cast<long double>(k.weight)*std::complex<long double>(function.evaluate(sample.moments.data()));
      bound+=static_cast<long double>(k.weight)*function.tail_bound(sample.moments.front());
    }
    total/=weight_sum;bound/=weight_sum;
    out<<energy<<' '<<total.real()<<' '<<total.imag()<<' '
        <<-total.imag()/kpm::occupation_detail::pi<<' '<<bound<<'\n';
  }
  out.close();
  Messages::info("KPM trace Green function written to "+path+".");
}

void Kpm::accumulate_local_greens(const std::vector<double>& energies,const double* moments,
    std::size_t width,std::size_t first,double center,double half,double weight,kpm::LdosBuffer& output)
{
  // Retain one coefficient vector, not an energies x moments x atoms table.
  const auto count=_ldos_atoms.size();
  for (std::size_t e=0; e<energies.size(); ++e)
  {
    const kpm::ResolventFunctional function(_num_moments,center,half,energies[e],_green_eta,_green_tolerance);
    for (std::size_t a=0; a<width; ++a)
    {
      const auto* local=moments+a*_num_moments;
      const auto value=function.evaluate(local);
      output[(3*e)*count+first+a]+=weight*value.real();
      output[(3*e+1)*count+first+a]+=weight*value.imag();
      output[(3*e+2)*count+first+a]+=weight*function.tail_bound(local[0]);
    }
  }
}

void Kpm::write_local_observables(const std::vector<double>& energies,kpm::LdosBuffer* jackson,
    kpm::LdosBuffer* tetrahedron,kpm::LdosBuffer* population,kpm::LdosBuffer* greens,double max_sigma)
{
  const auto& atoms=_hamiltonian->get_atomistic_structure()->get_structure_atoms();
  const auto count=_ldos_atoms.size();
  const auto directory=get_output_directory();
  if (population_outputs())
  {
    if (!population) throw SolveFailedException("Missing atomic population accumulator.");
    const auto path=directory+"/kpm_atomic_population.dat";
    auto out=observable_file(path);
    functional_header(out,_num_moments,max_sigma);
    out<<"# Orthogonal-basis electron populations; charge q/e=reference_electrons-N (not Bader charge)\n";
    for (auto index : _ldos_atoms)
    {
      const auto& atom=atoms[index];const auto& position=atom.get_position();
      out<<"# atom "<<index+1<<' '<<atom.get_specie().get_string()<<' '<<position(0)<<' '<<position(1)<<' '<<position(2);
      if (_plot_charge) out<<" reference_electrons "<<_charge_reference.at(atom.get_specie().get_string());
      out<<'\n';
    }
    out<<"# columns: mu_eV T_K atom_index N";
    if (_plot_charge) out<<" q_over_e";
    out<<'\n';
    for (std::size_t q=0; q<_occupation_points.size(); ++q)
      for (std::size_t col=0; col<count; ++col)
      {
        const double n=(*population)[q*count+col];
        out<<_occupation_points[q].mu<<' '<<_occupation_points[q].temperature<<' '<<_ldos_atoms[col]+1<<' '<<n;
        if (_plot_charge) out<<' '<<_charge_reference.at(atoms[_ldos_atoms[col]].get_specie().get_string())-n;
        out<<'\n';
      }
    out.close();
    Messages::info("KPM atomic populations/charges written to "+path+".");
  }
  if (_plot_local_greens)
  {
    if (!greens) throw SolveFailedException("Missing local Green-function accumulator.");
    const auto path=directory+"/kpm_local_greens_function.dat";
    auto out=observable_file(path);
    out<<"# Atom-projected trace of (E+i*eta-H)^-1; all atomic orbitals, no Jackson damping\n"
        <<"# eta_eV "<<_green_eta<<" tolerance "<<_green_tolerance<<" num_moments "<<_num_moments<<"\n"
        <<"# rho=-Im(G)/pi is Lorentz broadened, unlike Jackson LDOS; tail excludes probe/roundoff errors\n"
        <<"# columns: E_eV atom_index ReG_per_eV ImG_per_eV rho_states_per_eV tail_bound_per_eV\n";
    for (std::size_t e=0; e<energies.size(); ++e)
      for (std::size_t col=0; col<count; ++col)
      {
        const double real=(*greens)[(3*e)*count+col],imag=(*greens)[(3*e+1)*count+col];
        out<<energies[e]<<' '<<_ldos_atoms[col]+1<<' '<<real<<' '<<imag<<' '
            <<-imag/kpm::occupation_detail::pi<<' '<<(*greens)[(3*e+2)*count+col]<<'\n';
      }
    out.close();
    Messages::info("KPM atom-projected Green functions written to "+path+".");
  }
  if (!(_plot_pdos || _plot_ldos_statistics)) return;
  if (!jackson || energies.size()<2) throw SolveFailedException("Missing local spectral accumulators.");
  const auto group_header=[&](std::ostream& out)
  {
    out<<"# Groups are subsets of LDOS.atom_list; explicit groups can overlap\n";
    for (std::size_t g=0; g<_local_groups.size(); ++g)
    {
      out<<"# group "<<g+1<<' '<<_local_groups[g].name<<" atoms "<<_local_groups[g].columns.size()<<" indices";
      for (auto col : _local_groups[g].columns) out<<' '<<_ldos_atoms[col]+1;
      out<<'\n';
    }
  };
  std::ofstream pdos,statistics;
  if (_plot_pdos)
  {
    pdos=observable_file(directory+"/kpm_pdos.dat");group_header(pdos);
    pdos<<"# Group sums in states/eV (not per atom); methods 1=Jackson, 2=tetrahedron\n"
        <<"# columns: E_eV group_id method PDOS\n";
  }
  if (_plot_ldos_statistics)
  {
    statistics=observable_file(directory+"/kpm_ldos_statistics.dat");group_header(statistics);
    statistics<<"# Statistics of k-integrated atom LDOS, states/eV/atom; variance uses divisor n_atoms\n"
        <<"# log_typical uses density unit 1 state/eV/atom; exact zeros give typical=0/log_typical=-inf, no floor\n"
        <<"# Finite-cell/broadening/group statistics are not an eigenstate IPR or a localization proof\n"
        <<"# columns: E_eV group_id method n_atoms mean std typical log_typical zero_fraction min max\n";
  }
  for (std::size_t e=0; e+1<energies.size(); ++e)
    for (std::size_t g=0; g<_local_groups.size(); ++g)
      for (int method=1; method<=(tetrahedron?2:1); ++method)
      {
        auto* data=method==1?jackson:tetrahedron;
        long double sum=0,mean=0,m2=0,logs=0;
        double minimum=std::numeric_limits<double>::infinity(),maximum=0;
        std::size_t zeros=0,seen=0;
        for (auto col : _local_groups[g].columns)
        {
          const double value=(*data)[e*count+col];
          if (!std::isfinite(value) || value<0) throw SolveFailedException("Invalid atomic spectral weight.");
          sum+=value;minimum=std::min(minimum,value);maximum=std::max(maximum,value);
          ++seen;const long double delta=value-mean;mean+=delta/seen;m2+=delta*(value-mean);
          if (value==0) ++zeros; else logs+=std::log(value);
        }
        const double energy=0.5*(energies[e]+energies[e+1]);
        if (_plot_pdos) pdos<<energy<<' '<<g+1<<' '<<method<<' '<<sum<<'\n';
        if (_plot_ldos_statistics)
        {
          const long double log_typical=zeros ? -std::numeric_limits<long double>::infinity() : logs/seen;
          const long double typical=zeros ? 0 : std::exp(log_typical);
          statistics<<energy<<' '<<g+1<<' '<<method<<' '<<seen<<' '<<mean<<' '
              <<std::sqrt(std::max(0.0L,m2/seen))<<' '<<typical<<' '<<log_typical<<' '
              <<double(zeros)/seen<<' '<<minimum<<' '<<maximum<<'\n';
        }
      }
  if (_plot_pdos) {pdos.close();Messages::info("KPM grouped PDOS written to "+directory+"/kpm_pdos.dat");}
  if (_plot_ldos_statistics) {statistics.close();Messages::info("KPM LDOS statistics written to "+directory+"/kpm_ldos_statistics.dat");}
}
