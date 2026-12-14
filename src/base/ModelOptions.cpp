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
 * \file ModelOptions.C
 * \brief tiberCAD API implementation.
 */


#include "tibercad/base/ModelOptions.h"
#include "tibercad/io/Messages.h"
#include "tibercad/base/InitFailedException.h"

#include "vector_value.h"
#include "point.h"
#include "tensor_value.h"

#include <sstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <type_traits>
#include <iostream>
#include <list>
#include <algorithm>
#include <cassert>


using namespace std;


ModelOptions::ModelOptions(map<const string, string> options)
  : _options(options),
    _index(-1)
{
}


ModelOptions::ModelOptions(const ModelOptions& other) = default;



void
ModelOptions::set_name(const std::string& name)
{
  _name = name;
  set_option("name", get_option("name", name));
}


namespace
{
  ostringstream option_stream()
  {
    ostringstream stream;
    stream.imbue(locale::classic());
    stream << setprecision(numeric_limits<double>::max_digits10);
    return stream;
  }
}

template <typename T>
void
ModelOptions::set_option(const string& name, const T& value)
{
  auto stream = option_stream();
  stream << value;
  _options[name] = stream.str();
}


void
ModelOptions::set_option(const string& name, const libMesh::RealVectorValue& value)
{
  set_option(name, vector<double>{value(0), value(1), value(2)});
}


void
ModelOptions::set_option(const string& name, const libMesh::Point& value)
{
  set_option(name, vector<double>{value(0), value(1), value(2)});
}


void
ModelOptions::set_option(const string& name, const libMesh::RealTensor& value)
{
  auto stream = option_stream();
  stream << '(';
  for (unsigned int row = 0; row < 3; ++row)
  {
    if (row > 0)
      stream << ';';
    stream << value(row, 0) << ',' << value(row, 1) << ',' << value(row, 2);
  }
  stream << ')';
  _options[name] = stream.str();
}


template <typename T>
void
ModelOptions::set_option(const string& name, const vector<T>& value)
{
  if (value.empty())
  {
    _options[name].clear();
    return;
  }
  auto stream = option_stream();
  stream << '(';
  for (size_t i = 0; i < value.size(); ++i)
  {
    if (i > 0)
      stream << ',';
    if constexpr (std::is_same_v<T, string>)
      stream << quoted(value[i]);
    else
      stream << value[i];
  }
  stream << ')';
  _options[name] = stream.str();
}


void
ModelOptions::assign_value(const string& text, libMesh::RealVectorValue& value)
{
  Utils::extract_vector(text, value);
}


void
ModelOptions::assign_value(const string& text, libMesh::Point& value)
{
  Utils::extract_vector(text, value);
}


void
ModelOptions::assign_value(const string& text, libMesh::RealTensor& value)
{
  Utils::extract_tensor(text, value);
}



ModelOptions::OptionsMap::const_iterator
ModelOptions::_find(const std::string& name) const
{
  OptionsMap::const_iterator it(_options.find(name));
  _used.insert(name);

  return it;
/*
  size_t idx = 0;
  for ( ; (idx < name.size()) && (name[idx] != '!'); idx++);

  // this is the most usual case, I guess
  if (idx == name.size())
    return _options.find(name);

  string s(name.substr(0, idx));

  const OptionsMap::const_iterator end(_options.end());
  OptionsMap::const_iterator it(end);

  idx++;
  for ( ; (it == end) && (idx < name.size()); idx++)
  {
    s.push_back(name[idx]);
    it = _options.find(s);
  }
  return it;
*/
}



string
ModelOptions::get_raw_option_string(const string& name) const
{
  const string* value = find_raw_option(name);
  return value == nullptr ? string() : *value;
}

const string*
ModelOptions::find_raw_option(const string& name) const
{
  const auto it = _options.find(name);
  return it == _options.end() ? nullptr : &it->second;
}





void
ModelOptions::get_option(const string& name,
   libMesh::RealVectorValue& vec) const
{
  OptionsMap::const_iterator it(_find(name));

  if (it != _options.end())
    Utils::extract_vector(it->second, vec);
}


void
ModelOptions::get_option(const string& name,
    libMesh::Point& point) const
{
  OptionsMap::const_iterator it(_find(name));

  if (it != _options.end())
    Utils::extract_vector(it->second, point);
}

template <typename T>
void
ModelOptions::get_option(const string& name,
    vector<T>& vec) const
{
  OptionsMap::const_iterator it(_find(name));

  if (it != _options.end())
    Utils::extract_vector(it->second, vec);
}

template <typename T>
void
ModelOptions::get_option(const string& name,
    set<T>& data) const
{
  OptionsMap::const_iterator it(_find(name));

  if (it != _options.end())
  {
    vector<T> vec;
    Utils::extract_vector(it->second, vec);
    for (size_t i = 0; i < vec.size(); ++i)
      data.insert(vec[i]);
  }
}



template <typename T>
void
ModelOptions::get_option(const string& name,
    vector<vector<T> >& array) const
{
  vector<string> vec;
  get_option(name, vec);

  int n = vec.size();
  array.resize(n);

  for (int i = 0; i < n; i++)
    Utils::extract_vector(vec[i], array[i]);

}




void
ModelOptions::add_submodel(const string& name,
    const ModelOptions& options)
{
  SubmodelMap::iterator it(_submodels.insert(SubmodelMap::value_type(name, options)));
  assert(it != _submodels.end());
  it->second.set_key(name);

  // index will only be set if it is not already set in the input
  // options
  if (it->second._index < 0)
    it->second._index = (_submodels.count(name) - 1);
}


ModelOptions&
ModelOptions::operator=(const ModelOptions& rhs) = default;



ModelOptions&
ModelOptions::operator+=(const ModelOptions& rhs)
{
  if (!rhs._key.empty())
    _key = rhs._key;
  if (!rhs._name.empty())
    _name = rhs._name;


  OptionsMap::const_iterator it(rhs._options.begin());
  const OptionsMap::const_iterator end(rhs._options.end());

  for ( ; it != end; ++it)
    _options[it->first] = it->second;


  const_submodel_iterator subit(rhs.submodels_begin());
  const const_submodel_iterator subend(rhs.submodels_end());

  vector<const_submodel_iterator> ordered;
  ordered.reserve(rhs._submodels.size());

  for (int id = 0; subit != subend; ++subit, ++id)
  {
    if (ordered.size() <= id)
      ordered.resize(id+1);

    ordered[id] = subit;
  }

  for (int id = 0; id < ordered.size(); ++id)
    add_submodel(ordered[id]->first, ordered[id]->second);

  return *this;
}


ModelOptions&
ModelOptions::operator+=(const map<const string, string>& rhs)
{
  OptionsMap::const_iterator it = rhs.begin();
  const OptionsMap::const_iterator end = rhs.end();

  for ( ; it != end; ++it)
    _options[it->first] = it->second;


  return *this;
}



void
ModelOptions::clear(void)
{
  _options.clear();
  _submodels.clear();
  _used.clear();
}



void
ModelOptions::delete_all_submodels(void)
{
  _submodels.clear();
}



void
ModelOptions::print_all(void) const
{
  Messages m;
  m.info("ModelOptions content: {");
  OptionsMap::const_iterator it = _options.begin();
  const OptionsMap::const_iterator end = _options.end();

  m.indent();
  for ( ; it != end; ++it)
  {
    ostringstream os;
    os << it->first << " -> " << it->second << endl;
    m.info(os.str());
  }

  m.indent();
  if (!_submodels.empty())
  {
    ostringstream os;
    os << "Submodels:" << endl;
    m.info(os.str());
    const_submodel_iterator it(_submodels.begin());
    const const_submodel_iterator end(_submodels.end());
    for ( ; it != end; ++it)
    {
      ostringstream os;
      os << it->first << ":\n";
      m.info(os.str());
      (it->second).print_all();
    }
  }
  m.info("}");
}



void
ModelOptions::delete_submodel(submodel_iterator it)
{
  _submodels.erase(it);
}




void
ModelOptions::delete_submodels(const std::string& name)
{
  _submodels.erase(name);
}




bool
ModelOptions::check_unused(int mode) const
{
  bool found = false;

  // shortcut to disable all tests:
  //mode = 0;

  list<std::string> unused;

  OptionsMap::const_iterator it(_options.begin());
  OptionsMap::const_iterator end(_options.end());
  for ( ; it != end; ++it)
    if (_used.find(it->first) == _used.end())
      unused.push_back(it->first);

  if (!unused.empty())
  {
    found = true;

    if (mode > 0)
    {
      ostringstream os;
      os << "found unused options in block "
          << get_key();
      if (!get_name().empty())
        os << " (" << get_name() << ")";
      os << ": ";
      list<std::string>::iterator uit(unused.begin());
      os << *uit;
      ++uit;
      const list<std::string>::iterator uend(unused.end());
      for ( ; uit != uend; ++uit)
        os << ", " << *uit;

      switch (mode)
      {
        case 1:
          Messages::warning(os.str());
          break;

        default:
          throw InitFailedException(os.str());
          break;
      }

    }
  }

  return found;
}


// explicit instantiations


template
void ModelOptions::set_option<double>(const string&, const double&);

template
void ModelOptions::set_option<int>(const string&, const int&);

template
void ModelOptions::set_option<unsigned int>(const string&, const unsigned int&);

template
void ModelOptions::set_option<bool>(const string&, const bool&);

template
void ModelOptions::set_option<string>(const string&, const string&);


template
void ModelOptions::set_option<char>(const string&, const char&);
template
void ModelOptions::set_option<short>(const string&, const short&);
template
void ModelOptions::set_option<unsigned short>(const string&, const unsigned short&);
template
void ModelOptions::set_option<uint64_t>(const string&, const uint64_t&);

template
void ModelOptions::set_option<char>(const string&, const vector<char>&);
template
void ModelOptions::set_option<short>(const string&, const vector<short>&);
template
void ModelOptions::set_option<unsigned short>(const string&, const vector<unsigned short>&);

template
void ModelOptions::set_option<double>(const string&, const vector<double>&);

template
void ModelOptions::set_option<int>(const string&, const vector<int>&);

template
void ModelOptions::set_option<unsigned int>(const string&,
    const vector<unsigned int>&);

template
void ModelOptions::set_option<bool>(const string&, const vector<bool>&);

template
void ModelOptions::set_option<string>(const string&, const vector<string>&);



template
void
ModelOptions::get_option<double>(const string& name,
    vector<double>& vec) const;

template
void
ModelOptions::get_option<int>(const string& name,
    vector<int>& vec) const;

template
void
ModelOptions::get_option<unsigned int>(const string& name,
    vector<unsigned int>& vec) const;

template
void
ModelOptions::get_option<short>(const string& name,
    vector<short>& vec) const;


template
void
ModelOptions::get_option<bool>(const string& name,
    vector<bool>& vec) const;

template
void
ModelOptions::get_option<char>(const string& name,
    vector<char>& vec) const;

template
void
ModelOptions::get_option<string>(const string& name,
    vector<string>& vec) const;

template
void
ModelOptions::get_option<unsigned int>(const string& name,
    set<unsigned int>& vec) const;

template
void
ModelOptions::get_option<int>(const string& name,
    set<int>& vec) const;

template
void
ModelOptions::get_option<string>(const string& name,
    set<string>& vec) const;

template
void
ModelOptions::get_option<char>(const string& name,
    set<char>& vec) const;


template
void
ModelOptions::get_option<double>(const string& name,
    vector<vector<double> >& vec) const;

template
void
ModelOptions::get_option<int>(const string& name,
    vector<vector<int> >& vec) const;

template
void
ModelOptions::get_option<bool>(const string& name,
    vector<vector<bool> >& vec) const;

template
void
ModelOptions::get_option<char>(const string& name,
    vector<vector<char> >& vec) const;

template
void
ModelOptions::get_option<string>(const string& name,
    vector<vector<string> >& vec) const;

