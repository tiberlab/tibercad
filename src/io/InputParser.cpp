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
 * \file InputParser.C
 * \brief Internal tiberCAD code.
 *
 * \internal
 */


#include "InputParser.h"
#include "tibercad/utils/Utils.h"
#include "tibercad/base/InitFailedException.h"


#include <iostream>
#include <fstream>
#include <sstream>

#include <vector>
#include <string>
#include <regex>
#include <limits>
#include <cctype>
#include <boost/filesystem/operations.hpp>



using namespace std;



InputParser::InputParser(void) = default;

InputParser::~InputParser(void) = default;

void
InputParser::parse_file(const string file, ModelOptions& data)
{
  _defined = _initial_definitions;
  _active_files.clear();
  _conditionals.clear();
  _file.clear();
  line_counter = 1;

  ModelOptions parsed;
  read_file(file, parsed);
  data += parsed;
}


void
InputParser::read_file(const string& file, ModelOptions& data)
{
  namespace fs = boost::filesystem;
  fs::path path(file);
  if (path.is_relative() && !_file.empty())
  {
    const fs::path relative = fs::path(_file).parent_path() / path;
    // Older input files may give paths relative to the working directory.
    if (fs::exists(relative))
      path = relative;
  }

  boost::system::error_code error;
  const fs::path resolved = fs::canonical(path, error);
  if (error)
    fail("Cannot open input file for reading: " + path.string());

  const string source_path = resolved.string();
  if (!_active_files.insert(source_path).second)
    fail("Include cycle involving " + source_path);

  auto source = _sources.find(source_path);
  if (source == _sources.end())
  {
    ifstream input(source_path.c_str());
    if (!input)
      fail("Cannot open input file for reading: " + source_path);
    ostringstream contents;
    contents << input.rdbuf();
    if (input.bad())
      fail("Error reading " + source_path);
    source = _sources.emplace(source_path, contents.str()).first;
  }

  const string previous_file = _file;
  const unsigned int previous_line = line_counter;
  vector<bool> previous_conditionals;
  previous_conditionals.swap(_conditionals);

  _file = source_path;
  line_counter = 1;
  istringstream input(source->second);
  read_block(input, data);
  if (!_conditionals.empty())
    fail("Missing @endif");

  _conditionals.swap(previous_conditionals);
  _file = previous_file;
  line_counter = previous_line;
  _active_files.erase(source_path);
}


void
InputParser::fail(const string& message) const
{
  if (_file.empty())
    throw InitFailedException(message);
  throw InitFailedException(_file + ":" + to_string(line_counter) + ": " + message);
}


void
InputParser::add_defined(const string& name, const string& value)
{
  _initial_definitions[name] = value;
}


bool
InputParser::defined(const string& name) const
{
  return _defined.count(name) != 0;
}


string
InputParser::get_defined(const string& name) const
{
  const auto definition = _defined.find(name);
  return definition == _defined.end() ? string() : definition->second;
}


void
InputParser::expand_macro(string& in)
{
  // Keep the identifier of a runtime binding while expanding its initial value.
  string binding;
  if (!in.empty() && in.front() == '$')
  {
    const size_t initial_value = in.find('[');
    if (initial_value == string::npos)
      return;
    binding = in.substr(0, initial_value);
    in.erase(0, initial_value);
  }

  for (const auto& definition : _defined)
    in = std::regex_replace(in, std::regex(definition.first), definition.second);
  in.insert(0, binding);
}


void
InputParser::read_block(istream& input, ModelOptions& options, bool nested)
{
  while (true)
  {
    const string key = get_token(input);
    if (key == "}")
    {
      if (!nested)
        fail("Unexpected closing brace");
      return;
    }
    if (key.empty() && input.eof())
    {
      if (nested)
        fail("Missing closing brace");
      return;
    }
    if (key.empty() || key == "{" || key == "=")
      fail("Expected a keyword");

    if (key.front() == '@')
    {
      read_directive(key, input, options);
      continue;
    }

    const string next = get_token(input);
    if (next == "=")
    {
      skip_whitespaces(input);
      const int first = input.peek();
      if (first == EOF || first == '{' || first == '}' || first == '=')
        fail("Missing value for " + key);
      options.set_option(key, get_token(input));
      continue;
    }

    if (next != "{" && (next.empty() || get_token(input) != "{"))
      fail("Expected '=' or a block after " + key);

    ModelOptions block;
    read_block(input, block, true);
    if (next == "{")
      options.add_submodel(key, block);
    else
    {
      vector<string> names;
      Utils::extract_vector(next, names);
      for (const string& name : names)
      {
        ModelOptions named(block);
        named.set_name(name);
        options.add_submodel(key, named);
      }
    }
  }
}


void
InputParser::read_directive(const string& directive, istream& input,
    ModelOptions& options)
{
  if (directive == "@include")
  {
    const string file = get_token(input);
    if (file.empty())
      fail("Missing include filename");
    read_file(file, options);
  }
  else if (directive == "@define")
  {
    const string name = get_token(input, false);
    if (name.empty())
      fail("Missing macro name");
    istringstream arguments(get_until_eol(input));
    string value = get_token(arguments);
    for (string next = get_token(arguments); !next.empty(); next = get_token(arguments))
      value += " " + next;
    _defined[name] = value;
  }
  else if (directive == "@ifdef" || directive == "@ifndef")
  {
    const string name = get_token(input, false);
    if (name.empty())
      fail("Missing macro name");
    if (defined(name) == (directive == "@ifdef"))
      _conditionals.push_back(false);
    else if (skip_until_else_or_endif(input) == "@else")
      _conditionals.push_back(true);
  }
  else if (directive == "@else")
  {
    if (_conditionals.empty() || _conditionals.back())
      fail("Unexpected @else");
    if (skip_until_else_or_endif(input) != "@endif")
      fail("Duplicate @else");
    _conditionals.pop_back();
  }
  else if (directive == "@endif")
  {
    if (_conditionals.empty())
      fail("Unexpected @endif");
    _conditionals.pop_back();
  }
  else
    fail("Unknown directive " + directive);
}


string InputParser::get_token(istream& in_stream, bool expand)
{
  skip_whitespaces(in_stream);

  string token;

  int temp = 0;
  switch (temp = in_stream.get())
  {
    case '{':
    case '}':
    case '=':
      token += temp;
      return token;
      break;

    case '(':
      token += '(' + get_until_closing_brace(in_stream);
      if (expand)
        expand_macro(token);
      return token;
      break;

    case '"':
      token += get_until_closing_quotes(in_stream);
      break;

    case EOF:
      return token;
      break;

    default:
      in_stream.unget();
      //token += temp;
      break;
  }


  string tok;
  while (in_stream.good())
  {
    switch (temp = in_stream.get())
    {
      case '"':
        if (expand)
          expand_macro(tok);
        token += tok + get_until_closing_quotes(in_stream);
        tok.clear();
        break;

      case '{':
      case '}':
      case '(':
      case '=':
      case ' ':
      case '\n':
      case '\r':
      case '\t':
      case '#':
      case EOF:
        if (temp != EOF)
          in_stream.unget();
        if (expand)
          expand_macro(tok);
        token += tok;
        return token;
        break;

      default:
        tok += temp;
        break;
    }
  }

  return("");
}


string
InputParser::skip_until_else_or_endif(std::istream& in_stream)
{
  int depth = 0;
  while (true)
  {
    skip_whitespaces(in_stream);
    const bool directive = in_stream.peek() == '@';
    const string token = get_token(in_stream, false);
    if (token.empty() && in_stream.eof())
      fail("Missing @endif");
    if (!directive)
      continue;
    if (token == "@ifdef" || token == "@ifndef")
      ++depth;
    else if (token == "@endif")
    {
      if (depth == 0)
        return token;
      --depth;
    }
    else if (token == "@else" && depth == 0)
      return token;
  }
}

void
InputParser::skip_whitespaces(istream& input)
{
  while (true)
  {
    const int character = input.peek();
    if (character != EOF && std::isspace(character))
    {
      input.get();
      if (character == '\n')
        ++line_counter;
    }
    else if (character == '#')
    {
      input.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      if (!input.eof())
        ++line_counter;
    }
    else
      return;
  }
}


string InputParser::get_until_closing_brace(istream& in_stream)
{

  string value;
  int depth = 1;
  while (depth > 0)
  {
    int character = in_stream.get();
    if (character == EOF)
      fail("Missing closing parenthesis");
    if (character == '#')
    {
      in_stream.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      character = '\n';
    }
    if (character == '"')
    {
      value += '"' + get_until_closing_quotes(in_stream, true) + '"';
      continue;
    }
    if (character == '(')
      ++depth;
    else if (character == ')')
      --depth;
    else if (character == '\n')
      ++line_counter;
    value += character;
  }
  return value;
}

string
InputParser::get_until_closing_quotes(istream& input, bool preserve_escapes)
{
  string value;
  while (true)
  {
    int character = input.get();
    if (character == '"')
      return value;
    if (character == '\\')
    {
      if (preserve_escapes)
        value += '\\';
      character = input.get();
    }
    if (character == EOF)
      fail("Missing closing quote");
    if (character == '\n')
      ++line_counter;
    value += character;
  }
}


string InputParser::get_until_eol(istream& in_stream)
{
  string str;
  int temp = 0;

  while (in_stream)
  {
    temp = in_stream.get();

    if (temp == EOF)
      break;
    if ((temp == '\n') || (temp == '#'))
    {
      in_stream.unget();
      break;
    }
    else if (temp == '\\')
      skip_whitespaces(in_stream);
    else
      str += temp;
  }

  return str;
}
