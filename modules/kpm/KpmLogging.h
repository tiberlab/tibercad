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
 * \file KpmLogging.h
 * \brief Scoped filtering of provider messages during KPM sweeps.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_LOGGING_H
#define TC_KPM_LOGGING_H

#include <iostream>
#include <string>

namespace kpm
{
  // Ephemeral progress bypasses Messages::info, which tees to the simulation
  // log. Call only on the provider's root rank, outside worker regions.
  // Do not require a TTY: SLURM must still capture progress on job stdout.
  inline void progress(const std::string& message)
  {
    std::cout << "  " << message << '\n' << std::flush;
  }
}

#endif
