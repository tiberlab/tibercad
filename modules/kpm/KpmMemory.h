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
 * \file KpmMemory.h
 * \brief Memory allowances and workspace accounting.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_MEMORY_H
#define TC_KPM_MEMORY_H
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif
namespace kpm {
namespace memory_detail {
inline double number(const std::string& path) {
  std::ifstream in(path);std::string value;
  if(!(in>>value) || value=="max")return 0;
  try {return std::stod(value);}catch(...){return 0;}
}
inline void cgroup_limit(double& available,std::string path,bool v2) {
  const std::string root=v2?"/sys/fs/cgroup":"/sys/fs/cgroup/memory";
  if(path.empty() || path.front()!='/')return;
  for(;;) {
    const auto base=root+(path=="/"?"":path);
    const double limit=number(base+(v2?"/memory.max":"/memory.limit_in_bytes"));
    const double used=number(base+(v2?"/memory.current":"/memory.usage_in_bytes"));
    if(limit>0 && limit<double(std::numeric_limits<std::int64_t>::max())/2)
      available=std::min(available,std::max(0.0,limit-used));
    if(path=="/")break;
    const auto slash=path.find_last_of('/');
    path=slash==0?"/":path.substr(0,slash);
  }
}
}
inline double host_memory_headroom() {
  double available=std::numeric_limits<double>::infinity();
#if defined(__linux__)
  std::ifstream mem("/proc/meminfo");std::string line;
  while(std::getline(mem,line)) {
    std::istringstream input(line);std::string key;double kib=0;
    if(input>>key>>kib)if(key=="MemAvailable:"){available=kib*1024;break;}
  }
#endif
#if defined(_SC_AVPHYS_PAGES) && defined(_SC_PAGESIZE)
  const long pages=sysconf(_SC_AVPHYS_PAGES),page=sysconf(_SC_PAGESIZE);
  if(pages>0 && page>0 && available==std::numeric_limits<double>::infinity())
    available=double(pages)*page;
#endif
#if defined(__linux__)
  // Account for per-job/container memory, including limits on ancestors.
  std::ifstream groups("/proc/self/cgroup");
  while(std::getline(groups,line)) {
    const auto first=line.find(':'),last=line.find(':',first==std::string::npos?0:first+1);
    if(first==std::string::npos || last==std::string::npos)continue;
    const auto controllers=line.substr(first+1,last-first-1);
    if(controllers.empty())memory_detail::cgroup_limit(available,line.substr(last+1),true);
    else if((","+controllers+",").find(",memory,")!=std::string::npos)
      memory_detail::cgroup_limit(available,line.substr(last+1),false);
  }
#endif
  return available;
}
inline double optical_workspace_mb(double reserved) {
  const double available=host_memory_headroom(),mib=1048576.0;
  // Leave room for H, other modules, mandatory output arrays and the OS.
  if(available==std::numeric_limits<double>::infinity())return 512;
  const double spare=std::max(0.0,available-reserved);
  return std::min(8192.0,0.25*spare/mib);
}
}
#endif
