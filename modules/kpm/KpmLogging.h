/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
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
