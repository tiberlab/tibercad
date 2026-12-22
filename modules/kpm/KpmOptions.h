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
 * \file KpmOptions.h
 * \brief Lookup, inheritance and validation of KPM option blocks.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_OPTIONS_H
#define TC_KPM_OPTIONS_H

#include "tibercad/base/ModelOptions.h"
#include "tibercad/base/InitFailedException.h"
#include <initializer_list>
#include <iterator>
#include <string>

namespace kpm
{
// Configuration blocks describe one task, unlike repeatable Physics models.
inline const ModelOptions* option_block(const ModelOptions& parent, const std::string& name)
{
  const auto first = parent.submodels_begin(name);
  const auto end = parent.submodels_end(name);
  if (first == end) return nullptr;
  if (std::next(first) != end)
    throw InitFailedException("KPM accepts only one " + name + " block per scope.");
  return &first->second;
}

// Retain flat inputs as aliases. Only explicitly listed options can migrate
// between scopes; a nested value wins without changing unrelated options.
// Read the original sources as well as the returned copy so ModelOptions
// tracks consumed options in the user's input.
inline ModelOptions inherited_options(const ModelOptions& legacy, const ModelOptions* nested,
    std::initializer_list<const char*> keys)
{
  ModelOptions result;
  for (const auto* key : keys)
  {
    if (legacy.find_option(key))
      result.set_option(key, legacy.get_raw_option_string(key));
    if (nested && nested->find_option(key))
      result.set_option(key, nested->get_raw_option_string(key));
  }
  return result;
}

inline ModelOptions grouped_options(const ModelOptions& parent, const std::string& block,
    std::initializer_list<const char*> keys)
{
  return inherited_options(parent, option_block(parent, block), keys);
}
}
#endif
