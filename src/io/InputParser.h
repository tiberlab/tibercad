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
 * \file InputParser.h
 * \brief Private tiberCAD header.
 *
 * \internal
 */



#ifndef TC_INPUTPARSER_H
#define TC_INPUTPARSER_H

#include <iostream>
#include <fstream>

#include <map>
#include <set>
#include <string>
#include <vector>

#include "tibercad/base/TypeDefs.h"
#include "tibercad/base/ModelOptions.h"



//!  A parser  for  TIBERCAD input  text  file.
/*!
 * Parses an input text file composed by sections:
 *
 * key [name]
 * {
 *   key = value
 *   ...
 *
 *   key [name]
 *   {
 *     ...
 *   }
 * }
 *
 * special keywords: \c @include
 */
class InputParser
{

 public:

  //! Constructor
  InputParser(void);

  //! Destructor
  ~InputParser(void);


  //! Parse the file
  void parse_file(const std::string file, ModelOptions& data);


  //! Define a macro
  void add_defined(const std::string& name, const std::string& value = "");

  //! Check if a macro is defined
  bool defined(const std::string& name) const;

  //! Get the value of a defined macro
  std::string get_defined(const std::string& name) const;

  //! In-place expansion of macro
  void expand_macro(std::string& in);


 private:


  //! A line counter
  unsigned int line_counter;

  //! The current input file
  std::string _file;

  //! Definitions supplied by the caller and definitions for the current parse
  std::map<std::string, std::string> _initial_definitions;
  std::map<std::string, std::string> _defined;

  //! Source contents are reused when evaluating the input with new definitions
  std::map<std::string, std::string> _sources;
  std::set<std::string> _active_files;
  std::vector<bool> _conditionals;

  void read_file(const std::string& file, ModelOptions& data);

  void fail(const std::string& message) const;


  void read_block(std::istream& in_stream, ModelOptions& options, bool nested = false);

  void read_directive(const std::string& directive, std::istream& input,
      ModelOptions& options);

  std::string get_token(std::istream& in_stream, bool expand = true);

  void skip_whitespaces(std::istream& in_stream);

  std::string get_until_closing_brace(std::istream& in_stream);

  std::string get_until_closing_quotes(std::istream& input,
      bool preserve_escapes = false);

  std::string get_until_eol(std::istream& in_stream);

  std::string skip_until_else_or_endif(std::istream& in_stream);


};



#endif // endif define   TC_INPUTPARSER_H
