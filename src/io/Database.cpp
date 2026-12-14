/*
 * This file is part of tiberCAD.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file Database.C
 * \brief tiberCAD API implementation.
 */


#include "tibercad/io/Database.h"
#include "tibercad/utils/Utils.h"
#include "tibercad/io/Messages.h"
#include "DatabaseException.h"
#include "InputParser.h"

#include "getpot.h"
#include "dense_vector.h"

#include <boost/version.hpp>
#include <boost/filesystem/operations.hpp>


#include <fstream>
#include <iostream>
#include <sstream>
#include <iterator>
#include <set>


using namespace std;


string
Database::_default_path = "";


string
Database::_path = "";



namespace
{
  std::string crystal_type(const std::string& type)
  {
    if (type == "am" || type == "amorphous")
      return "none";
    if (type == "zincblende")
      return "zb";
    if (type == "wurtzite")
      return "wz";
    return type;
  }
}

Database::Database(const string& material,
    const string& datafile, const ModelOptions& options)
  : Database(material, datafile, options, "")
{
}

Database::Database(const string& material, const string& datafile,
    const ModelOptions& options, const string& inherited_structure)
  : _inherited_structure(inherited_structure),
    _is_alloy(false),
    _is_interface(false),
    _mixing_type(VCA)
{
  for (const char* key : {"structure", "alloy", "comp_A", "comp_B"})
    if (const auto* value = options.find_raw_option(key))
      _options.set_option(key, *value);
  set_material(material, datafile);
}

Database::Database(const Database& other) = default;

Database::~Database(void) = default;

Database&
Database::operator=(const Database& rhs) = default;



void
Database::load_material(const string& material, const string& datafile)
{
  close();
  _section.clear();
  _parameter_set.clear();
  _comp_db.clear();
  _comp_fractions.clear();
  _material = material;
  _is_interface = material.find('%') != string::npos;

  const auto find_material_file = [&](const string& name)
  {
    for (const string* directory : {&_path, &_default_path})
    {
      if (directory->empty())
        continue;
      const auto base = boost::filesystem::path(*directory) / name;
      for (const char* extension : {".tim", ".dat"})
      {
        const string candidate = base.string() + extension;
        if (check_data_file(candidate))
          return candidate;
      }
    }
    return string();
  };

  string df;
  if (datafile.empty())
  {
    df = find_material_file(material);

    // Try the alternate spelling when the first two species are reversed.
    if (df.empty() && !is_interface())
    {
      vector<string> species;
      Utils::camel_tokenize(material, species);
      if (species.size() >= 2)
      {
        std::swap(species[0], species[1]);
        string alternate;
        for (const string& element : species)
          alternate += element;
        df = find_material_file(alternate);
      }
    }
  }
  else
    df = find_file(datafile);

  const bool input_alloy = datafile.empty() &&
      _options.find_raw_option("comp_A") != nullptr &&
      _options.find_raw_option("comp_B") != nullptr;
  if (df.empty() && !is_interface() && !input_alloy)
    Messages::warning("Cannot open material data file for " + material);

  _datafile = df;
  _is_alloy = _options.find_option("alloy") || has_variable("alloy");
}


void
Database::set_material(const string& material, const string& datafile)
{
  load_material(material, datafile);
  if (!is_alloy() && !is_interface())
    return;

  vector<string> components;
  get_components(components);
  const string local_type = is_alloy() ? local_structure() : string();
  const string& type = local_type.empty() ? _inherited_structure : local_type;
  for (const string& component : components)
  {
    if (component.empty())
      throw DatabaseException("Missing component for material " + material);
    _comp_db.push_back(Database(component, "", ModelOptions(), type));
  }
}


void
Database::select_structure(ModelOptions& data) const
{
  const auto* requested = _options.find_raw_option("structure");
  const auto begin = data.submodels_begin("Structure");
  const auto end = data.submodels_end("Structure");
  if (begin == end)
  {
    const string type = crystal_type(data.get_raw_option_string("structure"));
    if (_datafile.empty() && _options.find_raw_option("alloy") != nullptr &&
        requested != nullptr && !requested->empty())
    {
      data.set_option("structure", *requested);
      return;
    }
    if (requested != nullptr && !requested->empty() &&
        crystal_type(*requested) != (type.empty() ? "none" : type))
      throw DatabaseException("Unknown structure '" + *requested +
          "' for material " + _material + " in " + _datafile);
    return;
  }

  const string default_name = data.get_raw_option_string("default_structure");
  const ModelOptions* default_block = nullptr;
  const ModelOptions* explicit_block = nullptr;
  const ModelOptions* compatible_block = nullptr;
  size_t compatible_count = 0;
  string names;
  std::set<string> seen;
  for (auto it = begin; it != end; ++it)
  {
    const auto& block = it->second;
    const auto& name = block.get_name();
    if (name.empty() || !seen.insert(name).second)
      throw DatabaseException("Missing or duplicate Structure name in " + _datafile);
    if (!names.empty())
      names += ", ";
    names += name;
    if (name == default_name)
      default_block = &block;
    if (requested != nullptr && name == *requested)
      explicit_block = &block;
    const string type = crystal_type(block.get_option("structure", name));
    if (!_inherited_structure.empty() && type == _inherited_structure)
    {
      compatible_block = &block;
      ++compatible_count;
    }
  }

  const string context = " for material " + _material + " in " + _datafile +
      ". Available structures: " + names;
  if (!default_name.empty() && default_block == nullptr)
    throw DatabaseException("Unknown default structure '" + default_name + "'" + context);

  const ModelOptions* selected = nullptr;
  if (requested != nullptr && !requested->empty())
  {
    if (explicit_block == nullptr)
      throw DatabaseException("Unknown structure '" + *requested + "'" + context);
    selected = explicit_block;
  }
  else if (!_inherited_structure.empty())
  {
    if (compatible_count == 1)
      selected = compatible_block;
    else if (default_block != nullptr && crystal_type(default_block->get_option(
        "structure", default_name)) == _inherited_structure)
      selected = default_block;
    else
      throw DatabaseException("Cannot choose a structure of type '" +
          _inherited_structure + "' for an alloy component" + context);
  }
  else if (default_block != nullptr)
    selected = default_block;
  else if (seen.size() == 1)
    selected = &begin->second;
  else
    throw DatabaseException("Specify a structure" + context);

  ModelOptions resolved(*selected);
  resolved.set_option("structure", resolved.get_option("structure", resolved.get_name()));
  data = resolved;
}


void
Database::do_open(void) const
{
  if (boost::filesystem::path(_datafile).extension() == ".tim" || _datafile.empty())
  {
    auto data = std::make_shared<ModelOptions>();
    if (!_datafile.empty())
      InputParser().parse_file(_datafile, *data);
    select_structure(*data);
    _data = data;
  }
  else
  {
    auto data = std::make_shared<GetPot>(_datafile);
    const auto* requested = _options.find_raw_option("structure");
    if (requested != nullptr && !requested->empty() &&
        crystal_type(*requested) != crystal_type((*data)("structure", "none")))
      throw DatabaseException("Unknown structure '" + *requested +
          "' for material " + _material + " in " + _datafile);
    _legacy_data = data;
  }
}


string
Database::local_structure() const
{
  open();
  if (_legacy_data)
    return crystal_type((*_legacy_data)("structure", ""));
  return crystal_type(_data->get_raw_option_string("structure"));
}


string
Database::get_structure() const
{
  const string type = local_structure();
  if (!type.empty())
    return type;
  if (is_alloy() && !_comp_db.empty())
    return _comp_db.front().get_structure();
  return "none";
}


string
Database::get_structure_name() const
{
  open();
  if (_data && !_data->get_name().empty())
    return _data->get_name();
  return get_structure();
}


void
Database::set_interface(const string& datafile, const Database& first, const Database& second)
{
  load_material(first.get_material() + "%" + second.get_material(), datafile);
  _comp_db = {first, second};
}


void
Database::close()
{
  _data.reset();
  _legacy_data.reset();
}


void
Database::set_section(const string& section) const
{
  _section = section;
  _parameter_set.clear();

  for (const Database& component : _comp_db)
    component.set_section(section);
}


Database
Database::for_section(const string& section, const string& parameter_set) const
{
  open();
  Database selected(*this);
  selected.set_section(section);
  selected._parameter_set = parameter_set;
  selected.material_section();
  return selected;
}


string
Database::get_parameter_set() const
{
  open();
  const ModelOptions* section = material_section();
  return section == nullptr ? string() : section->get_name();
}


const ModelOptions*
Database::find_section(const string& section) const
{
  const ModelOptions* block = _data.get();
  istringstream path(section);
  string key;
  while (block != nullptr && getline(path, key, '/'))
  {
    // A native lattice block can also provide the legacy atomic-basis section.
    if (key == "atomistic_structure" && !block->has_submodel(key))
      key = "lattice";
    const auto first = block->submodels_begin(key);
    const auto end = block->submodels_end(key);
    if (first == end)
      return nullptr;
    if (std::next(first) != end)
      throw DatabaseException("Ambiguous material section '" + section + "' in " + _datafile);
    block = &first->second;
  }
  return block;
}


const ModelOptions*
Database::material_section() const
{
  const ModelOptions* block = find_section(_section);
  if (block == nullptr || !block->has_submodel("ParameterSet"))
  {
    if (!_parameter_set.empty())
      throw DatabaseException("Unknown parameter set '" + _parameter_set +
          "' for section '" + _section + "' in " + _datafile);
    return block;
  }

  const string context = " for section '" + _section + "' in " + _datafile;
  const string default_set = block->get_raw_option_string("default");
  const ModelOptions* fallback = nullptr;
  const ModelOptions* selected = nullptr;
  std::set<string> names;
  for (auto it = block->submodels_begin("ParameterSet");
      it != block->submodels_end("ParameterSet"); ++it)
  {
    const string& name = it->second.get_name();
    if (name.empty() || !names.insert(name).second)
      throw DatabaseException("Missing or duplicate parameter set name" + context);
    if (name == default_set)
      fallback = &it->second;
    if (name == _parameter_set)
      selected = &it->second;
  }

  if (fallback == nullptr)
    throw DatabaseException("A valid default parameter set is required" + context);
  if (_parameter_set.empty())
    return fallback;
  if (selected == nullptr)
    throw DatabaseException("Unknown parameter set '" + _parameter_set + "'" + context);
  return selected;
}


const string*
Database::find_local_option(const string& variable) const
{
  const auto* block = material_section();
  const auto* value = block == nullptr ? nullptr : block->find_raw_option(variable);
  if (value == nullptr && _section == "lattice" && _parameter_set.empty())
  {
    // Older native files stored the basis separately from the cell geometry.
    const auto* basis = find_section("atomistic_structure");
    if (basis != nullptr && basis != block)
      value = basis->find_raw_option(variable);
  }
  return value;
}


string
Database::legacy_key(const string& variable) const
{
  const string key = _section.empty() ? variable : _section + "/" + variable;
  if (_section == "lattice" && !_legacy_data->have_variable(key.c_str()))
    return "atomistic_structure/" + variable;
  return key;
}


template <typename T>
T
Database::get_local(const string& variable, T default_value) const
{
  open();
  if (_legacy_data)
  {
    if (!_parameter_set.empty())
      material_section();
    const string key = legacy_key(variable);
    return (*_legacy_data)(key.c_str(), default_value);
  }

  const auto* value = find_local_option(variable);
  return value == nullptr ? default_value : Utils::convert<T>(*value);
}



void
Database::get_components(vector<string>& comp) const
{
  if (is_alloy())
  {
    const Database root = for_section("");
    comp.resize(2);
    comp[0] = _options.get_option("comp_A", root.get_local("comp_A", string()));
    comp[1] = _options.get_option("comp_B", root.get_local("comp_B", string()));
  }
  else if (is_interface())
  {
    comp.resize(2);
    size_t pos = _material.find("%", 0);
    comp[0] = _material.substr(0, pos);
    comp[1] = _material.substr(pos + 1, _material.size() - pos);
  }
}


bool
Database::check_data_file(const string& name)
{
  bool ans = true;

  ifstream infile;
  infile.open(name.c_str());
  //if (infile.fail() || !infile.good() || (infile.rdbuf()->in_avail() == 0))
  if (infile.fail() || !infile.good())
    ans = false;

  return ans;
}


void
Database::set_search_path(const string& path)
{
  if (path.size() > 0)
  {
#if BOOST_VERSION >= 104700
    boost::filesystem::path p(path);
#else
    boost::filesystem::path p(path, boost::filesystem::native);
#endif
    if (!boost::filesystem::exists(p) || !boost::filesystem::is_directory(p))
    {
      string msg("\'");
      msg += path + "\' is not a valid directory for searchpath";
      throw DatabaseException(msg);
    }
  }

  _path = path;
}


const string&
Database::get_search_path(void)
{
  if (_path.size() != 0) return _path;

  return _default_path;
}


void
Database::set_default_search_path(const string& path)
{
  if (path.size() > 0)
  {
#if BOOST_VERSION >= 104700
    boost::filesystem::path p(path);
#else
    boost::filesystem::path p(path, boost::filesystem::native);
#endif
    if (!boost::filesystem::exists(p) || !boost::filesystem::is_directory(p))
    {
      string msg("\'");
      msg += path + "\' is not a valid directory for default searchpath";
      throw DatabaseException(msg);
    }
  }

  _default_path = path;
}


const string
Database::find_file(const string& file) const
{

  

  // Needs boost >1.41
  boost::filesystem::path p(file);
  if (!p.is_relative())
    return check_data_file(file) ? file : string();
  p = _path / p;

  if ((_path.size() == 0) || !check_data_file(p.string()))
  {
    p = boost::filesystem::path(_default_path) / file;

    if ((_default_path.size() == 0) || (!check_data_file(p.string())))
    {
      p = "";
    }
  }

  return p.string();
}




void
Database::require_variable(const string& variable) const
{
  if (!has_variable(variable))
  {
    string msg("Variable \'");
    msg += variable + "\' is required in section \'" + _section
      + "\' of material data file " + _datafile;
    throw DatabaseException(msg);
  }
}



template <typename T>
T
Database::get(const string& variable, T default_value,
    bool required) const
{
  open();

  T result;

  if (is_alloy() && (_mixing_type != NONE))
  {
    size_t n = get_number_of_components();
    result = _comp_db[0].get(variable, default_value, required);
    for (size_t i = 1; i < n; i++)
      if (result != _comp_db[i].get(variable, default_value, required))
      {
        ostringstream os;
        os << "In database of " << get_material() << ": parameter "
          << variable << " in section " << get_section()
          << " has different values in the alloy components.";
        Messages::warning(os.str());
      }
  }
  else
  {
    if (required) require_variable(variable);
    result = get_local(variable, default_value);
  }

  return result;
}





template <typename T>
void
Database::get(const string& variable, vector<T>& data, bool required) const
{
  open();

  if (required) require_variable(variable);
  else if (!has_variable(variable)) return;

  size_t n = data.size();
  string s(get(variable, ""));
  Utils::extract_vector(s, data);

  if ((n > 0) && (data.size() != n))
  {
    ostringstream msg;
    msg << "Variable \'" << variable << "\' in section \'" << _section
      << "\' of material data file " << _datafile
      << " has to provide a vector with " << n << " components";
    throw DatabaseException(msg.str());
  }
}



template <typename T>
void
Database::get(const string& variable,
    vector<vector<T> >& data, bool required) const
{
  open();

  if (required) require_variable(variable);
  else if (!has_variable(variable)) return;

  string s(get(variable, ""));
  vector<string> vec;
  Utils::extract_vector(s, vec);

  size_t n = vec.size();
  data.resize(n);
  for (size_t i = 0; i < n; i++)
  {
    size_t ns = data[i].size();
    Utils::extract_vector(vec[i], data[i]);
  }
}



bool
Database::has_variable(const string& variable) const
{
  open();

  if (_legacy_data)
  {
    const string key = legacy_key(variable);
    return _legacy_data->have_variable(key.c_str());
  }

  return find_local_option(variable) != nullptr;
}


bool
Database::has_value(const string& variable) const
{
  if (has_variable(variable))
    return true;

  if (is_alloy() && _mixing_type != NONE)
    for (const Database& component : _comp_db)
      if (component.has_value(variable))
        return true;

  return false;
}


void
Database::set_alloy_composition(std::vector<double>& fractions)
{
  _comp_fractions = fractions;

  size_t n = fractions.size();
  if (n != get_number_of_components())
  {
    ostringstream os;
    os << "You tried to assign molar fractions for " << n << " components "
      << "to the alloy " << get_material() << " which has only "
      << get_number_of_components() << " components.";
    throw DatabaseException(os.str());
  }

  double tot = 0;
  for (size_t i = 0; i < n; i++)
  {
    tot += fractions[i];
  }
  if (!Utils::almost_equal::compare(tot, 1.0))
  {
    ostringstream os;
    os << "The molar fractions assigned "
      << "to the alloy " << get_material() << " do not sum to unity ("
      << "sum = " << tot << ").";
    throw DatabaseException(os.str());
  }
}



string
Database::get(const string& variable, const string& default_value, bool required) const
{
  open();
  string result;

   if (is_alloy() && (_mixing_type != NONE))
   {
     //for alloys we always get the string of the first component
     result = _comp_db[0].get(variable, default_value, required);

    // override from alloy DB
    result = get_local(variable, result);
   }
   else
   {
     if (required) require_variable(variable);
     result = get_local(variable, default_value);
   }

   return result;
}


string
Database::get(const string& variable,
    const char* default_value, bool required) const
{
  return get(variable, string(default_value), required);
}




//
// the specializations of get(...) for double do the mixing in case of alloys
//
// TODO for now this does only VCA
//

template <>
double
Database::get(const string& variable, double default_value,
    bool required) const
{
  open();

  double result = 0;

  if (is_alloy() && (_mixing_type != NONE))
  {
    size_t n = get_number_of_components();

    for (size_t i = 0; i < n; i++)
    {
      result += _comp_fractions[i] * _comp_db[i].get(variable, default_value, required);
    }

    if (n == 2)
    {
      double bow = get_local("bow_" + variable, 0.0);
      result -= bow * _comp_fractions[0] * _comp_fractions[1];
    }

    // override from alloy DB
    result = get_local(variable, result);

  }
  else
  {
    if (required) require_variable(variable);
    result = get_local(variable, default_value);
  }

  return result;
}


template <>
void
Database::get(const string& variable, vector<double>& data, bool required) const
{
  open();

  if (is_alloy() && (_mixing_type != NONE))
  {
    size_t n = get_number_of_components();

    libMesh::DenseVector<double> tmp(data);
    _comp_db[0].get(variable, tmp.get_values(), required);
    tmp.scale(_comp_fractions[0]);

    libMesh::DenseVector<double> result(tmp);

    for (size_t i = 1; i < n; i++)
    {
      tmp = data;
      _comp_db[i].get(variable, tmp.get_values(), required);
      if (tmp.size() != result.size())
      {
        ostringstream os;
        os << "Array " << variable << " has different size "
          << "in the databases of the alloy components of "
          << get_material() << ".";
        throw DatabaseException(os.str());
      }
      result.add(_comp_fractions[i], tmp);
    }

    if (n == 2)
    {
      size_t nr = result.size();
      libMesh::DenseVector<double> bow(nr);
      string s(get_local("bow_" + variable, string()));
      Utils::extract_vector(s, bow.get_values());
      if (bow.size() == 1)
        bow.get_values() = vector<double>(nr, bow(0));
      result.add(-(_comp_fractions[0] * _comp_fractions[1]), bow);
    }

    data = result.get_values();

  }
  else
  {
    if (required) require_variable(variable);
  }

  // override from alloy file if present
  if (has_variable(variable))
  {

    size_t n = data.size();
    string s(get(variable, ""));
    Utils::extract_vector(s, data);

    if ((n > 0) && (data.size() != n))
    {
      ostringstream msg;
      msg << "Variable \'" << variable << "\' in section \'" << _section
        << "\' of material data file " << _datafile
        << " has to provide a vector with " << n << " components";
      throw DatabaseException(msg.str());
    }
  }
}



template <>
void
Database::get(const string& variable,
    vector<vector<double> >& data, bool required) const
{
  open();

  if (is_alloy() && (_mixing_type != NONE))
  {
    size_t n = get_number_of_components();

    vector<vector<double> > tmp(data);
    _comp_db[0].get(variable, tmp, required);

    vector<vector<double> > result(tmp);

    for (size_t i = 1; i < n; i++)
    {
      tmp = data;
      _comp_db[i].get(variable, tmp, required);
      if (tmp.size() != result.size())
      {
        ostringstream os;
        os << "Array " << variable << " has different size "
          << "in the databases of the alloy components of "
          << get_material() << ".";
        throw DatabaseException(os.str());
      }
      for (size_t j = 0; j < tmp.size(); ++j)
      {
        if (tmp[j].size() != result[j].size())
        {
          ostringstream os;
          os << "Array " << variable << " has different size "
            << "in the databases of the alloy components of "
            << get_material() << ".";
          throw DatabaseException(os.str());
        }
        for (size_t k =0; k < tmp[j].size(); k++)
          result[j][k] += _comp_fractions[i] * tmp[j][k];
      }
    }

    /*
    if (n == 2)
    {
      size_t nr = result.size();
      DenseVector<double> bow(nr);
      string s(get_local("bow_" + variable, string()));
      Utils::extract_vector(s, bow.get_values());
      if (bow.size() == 1)
        bow.get_values() = vector<double>(nr, bow(0));
    }
    */

    data = result;
  }
  else
  {
    if (required) require_variable(variable);
  }

  if (has_variable(variable))
  {

    string s(get(variable, ""));
    vector<string> vec;
    Utils::extract_vector(s, vec);

    size_t n = vec.size();
    if ((data.size() > 0) && (data.size() != n))
    {
      ostringstream msg;
      msg << "Variable \'" << variable << "\' in section \'" << _section
        << "\' of material data file " << _datafile
        << " has to provide an array with " << data.size() << " rows";
      throw DatabaseException(msg.str());
    }

    data.resize(n);
    for (size_t i = 0; i < n; i++)
    {
      size_t ns = data[i].size();
      Utils::extract_vector(vec[i], data[i]);
      if ((ns > 0) && (data[i].size() != ns))
      {
        ostringstream msg;
        msg << "Row " << (i + 1) << " of variable \'" << variable
          << "\' in secton \'" << _section
          << "\' of material data file " << _datafile
          << " has to have " << ns << " components";
        throw DatabaseException(msg.str());
      }
    }
  }
}



void
Database::get(const std::string& variable, libMesh::RealVectorValue& data,
    bool required) const
{

  vector<double> data_vec;

  get(variable, data_vec, required);

  switch (data_vec.size())
  {
    case 1:
      data(0) = data(1) = data(2) = data_vec[0];
      break;

    case 2:
      data(0) = data(1) = data_vec[0];
      data(2) = data_vec[1];
      break;

    case 3:
      data(0) = data_vec[0];
      data(1) = data_vec[1];
      data(2) = data_vec[2];
      break;

    default:
      break;
  }

}

void
Database::get(const string& variable, libMesh::RealTensor& tensor, 
    bool required) const
{
  open();

  if (is_alloy() && (_mixing_type != NONE))
  {
    size_t n = get_number_of_components();

    libMesh::RealTensor tmp;

    for (size_t i = 0; i < n; i++)
    {
      _comp_db[i].get(variable, tmp, required);

      tensor += _comp_fractions[i] * tmp;
    }

    if (n == 2)
    {
      libMesh::RealTensor bow;
      string s(get_local("bow_" + variable, string("0.0")));

      Utils::extract_tensor(s, bow);

      tensor -= bow * _comp_fractions[0] * _comp_fractions[1];

    }

  }
  else
  {
    if (required) require_variable(variable);
  }
  if (has_variable(variable))
  {
    string s(get(variable, ""));
    Utils::extract_tensor(s, tensor);
  }

}




// explicit instantiations

template
int Database::get(const string&, int, bool) const;

template
unsigned int Database::get(const string&, unsigned int, bool) const;

template
char Database::get(const string&, char, bool) const;

template
bool Database::get(const string&, bool, bool) const;

//template
//const char* Database::get(const string&, const char*, bool) const;


template
void Database::get(const string&, vector<int>&, bool) const;

template
void Database::get(const string&, vector<bool>&, bool) const;

template
void Database::get(const string&, vector<string>&, bool) const;



template
void Database::get(const string&,
    vector<vector<int> >&, bool) const;

template
void Database::get(const string&,
    vector<vector<bool> >&, bool) const;

template
void Database::get(const string&,
    vector<vector<string> >&, bool) const;




