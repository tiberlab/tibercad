/*  
 * This file is part of the tiberCAD module tmm.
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
 * \file TmmBulkModel.C
 * \brief tiberCAD tmm module implementation.
 *
 * \note This file is part of module tmm.
 */


#include "TmmBulkModel.h"
#include "tibercad/io/Database.h"
#include "tibercad/io/Messages.h"
#include "tibercad/physics/Material.h"

#include <boost/filesystem/operations.hpp>

#include <algorithm>

using std::string;
using namespace libMesh;


TiberModelObject*
TmmBulkModel::_create(const ModelOptions& options)
{
  return new TmmBulkModel(options);
}


inline
TmmBulkModel::TmmBulkModel(const ModelOptions& options) :
  PhysicalModel(options)
{


}



void
TmmBulkModel::_destroy(TiberModelObject* p)
{
  delete p;
}


TmmBulkModel*
TmmBulkModel::create(const Material* mat, const ModelOptions& options)
{
  string type("default");
  options.get_option("type", type);

  TmmBulkModel* pm = NULL;
  if (type == "default")
  {
    // we create the default model from explicit creation method
    pm = PhysicalModel::create<TmmBulkModel>(_create, _destroy, mat, options);

  }
  else
  {
    // there is no such model, at the moment
    type = "bulk_model" + type;
    pm = PhysicalModel::create<TmmBulkModel>(type, mat, options);
  }

  return(pm);

}

std::pair<double, double>
TmmBulkModel::interpolate(double wavelength) const
{
  if (wavelength <= _wavelengths.front())
    return {_n_data.front(), _k_data.front()};
  if (wavelength >= _wavelengths.back())
    return {_n_data.back(), _k_data.back()};

  const double dx = (_wavelengths.back() - _wavelengths.front()) / _addressing.size();
  const auto index = std::min(static_cast<size_t>((wavelength - _wavelengths.front()) / dx),
      _addressing.size() - 1);

  unsigned int ctr = _addressing[index];

  while ((ctr < _wavelengths.size()) && (_wavelengths[ctr] < wavelength))
    ++ctr;

  double n, k;

  if (ctr == 0)
  {
    n = _n_data[0];
    k = _k_data[0];
  }
  else if (ctr == _wavelengths.size())
  {
    n = _n_data.back();
    k = _k_data.back();
  }
  else
  {
    double x1 = _wavelengths[ctr - 1];
    double x2 = _wavelengths[ctr];

    double frac = (wavelength - x1) / (x2 - x1);
    n = (_n_data[ctr] - _n_data[ctr - 1]) * frac + _n_data[ctr - 1];
    k = (_k_data[ctr] - _k_data[ctr - 1]) * frac + _k_data[ctr - 1];
  }

  return(std::make_pair(n, k));
}


libMesh::Complex
TmmBulkModel::get_permittivity(double lambda) const
{
  auto nk = interpolate(lambda);

  libMesh::Complex eps(nk.first, nk.second);
  eps = eps * eps;

  return(eps);
}

libMesh::Complex
TmmBulkModel::get_refractive_index(double lambda) const
{
  auto nk = interpolate(lambda);

  libMesh::Complex ri(nk.first, nk.second);

  return(ri);
}

double
TmmBulkModel::get_coherent_index(void) const
{

  double ri = _incoherent_index;

  return(ri);
}

double
TmmBulkModel::get_emission_power(void) const
{

  double ri = _emission_power;

  return(ri);
}



void
TmmBulkModel::do_init(void)
{
  const auto db = get_database_section("permittivity");

  const bool from_input = has_option("optical_data");
  string source;
  read_const_option("optical_data", source, db);
  if (source.empty())
    throw InitFailedException("No optical_data specified for " + db.get_material());

  namespace fs = boost::filesystem;
  fs::path file(source);
  if (!from_input && (file.is_relative() || !fs::is_regular_file(file)))
  {
    // Database strings fall back to the first alloy component.
    const Database* provider = &db;
    while (provider->is_alloy() && provider->get_alloy_mixing() != Database::NONE
        && !provider->has_variable("optical_data"))
      provider = &provider->get_component_database(0);
    // Legacy databases can spell a material-relative path with a leading slash.
    file = fs::path(provider->get_data_file()).parent_path() / file.relative_path();
  }

  load_optical_data(file.string());
  read_option("Incoherency", _incoherent_index);
}


void
TmmBulkModel::load_optical_data(const string& file)
{
  if (!boost::filesystem::is_regular_file(file))
    throw InitFailedException("Cannot read optical data from " + file);

  std::ifstream input(file);
  std::vector<double> wavelengths, n_data, k_data;
  for (string line; std::getline(input, line);)
  {
    std::istringstream row(line);
    double wavelength, n, k;
    if (row >> wavelength >> n >> k)
    {
      wavelengths.push_back(wavelength);
      n_data.push_back(n);
      k_data.push_back(k);
    }
  }

  if (input.bad() || wavelengths.empty())
    throw InitFailedException("No readable optical data in " + file);
  if (!std::is_sorted(wavelengths.begin(), wavelengths.end()))
    throw InitFailedException("Optical wavelengths are out of order in " + file);

  _datafile = file;
  _wavelengths = std::move(wavelengths);
  _n_data = std::move(n_data);
  _k_data = std::move(k_data);

  // _addressing is used for faster access during interpolation
  double min = _wavelengths.front();
  double max = _wavelengths.back();
  const int N = 50;
  double dx = (max - min) / N;
  _addressing.resize(N);

  unsigned int ctr = 0;
  for (unsigned int i = 0; i < N; ++i)
  {
    double x = min + i * dx;

    while ((ctr < _wavelengths.size()) && (_wavelengths[ctr] < x))
      ++ctr;

    _addressing[i] = ctr;
  }
}


void
TmmBulkModel::do_print_info(void)
{
  Messages::info("Reading optical data from " + _datafile);
  std::ostringstream os;
  os << "wavelength range: " << _wavelengths.front() << " - " << _wavelengths.back() << " nm";
  Messages::info(os.str());
}


void
TmmBulkModel::prepare_submodels(void)
{

  create_submodels(_DS, "dipole_source");
}


void
TmmBulkModel::calculate(const libMesh::Elem* elem, const libMesh::Point& point, double lambda)
{
  _emission_power = 0;
  for (ID n = 0; n < _DS.size(); n++)
  {
    _DS[n]->calculate(elem, point, lambda);
    _emission_power += _DS[n]->get_emission_power();
  }

}
