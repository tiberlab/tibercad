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
 * \file thread_scope.cpp
 * \brief Regression checks for scoped KPM OpenMP settings.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "../KpmThreadScope.h"
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef __linux__
#include <sched.h>
#endif

namespace {
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
std::string value(const char* key) {
  const auto text = std::getenv(key);
  return text ? std::string("set:") + text : "unset";
}
#ifdef _OPENMP
int child_limit() {
  int result = 0;
#pragma omp parallel num_threads(1)
  {
#pragma omp single
    result = omp_get_max_threads();
  }
  return result;
}
#endif
}
int main(int argc, char** argv) {
  try {
    const int expected = argc > 1 ? std::stoi(argv[1]) : 4;
    const char* keys[] = {"OMP_NUM_THREADS", "OMP_DYNAMIC", "OMP_PROC_BIND",
      "OMP_PLACES", "OMP_MAX_ACTIVE_LEVELS", "OMP_THREAD_LIMIT",
      "GOMP_CPU_AFFINITY", "KMP_AFFINITY", "I_MPI_PIN",
      "OMPI_MCA_hwloc_base_binding_policy", "CUDA_DEVICE_ORDER", "CUDA_VISIBLE_DEVICES"};
    std::string before[sizeof(keys)/sizeof(*keys)];
    for (std::size_t i=0; i<sizeof(keys)/sizeof(*keys); ++i) before[i]=value(keys[i]);
#ifdef _OPENMP
    // Let the runtime apply any explicit binding before sampling affinity.
    (void)child_limit();
#endif
#ifdef __linux__
    cpu_set_t affinity_before{}, affinity_after{};
    const bool affinity_known = sched_getaffinity(0,sizeof(affinity_before),&affinity_before)==0;
#endif
#ifdef _OPENMP
    // Model serial libMesh lowering only the caller's first thread limit.
    const int initial = omp_get_max_threads(), initial_dynamic = omp_get_dynamic();
    const auto dynamic_environment = std::getenv("OMP_DYNAMIC");
    const bool explicit_dynamic = dynamic_environment && *dynamic_environment;
    // Exercise restoration of a runtime setting even when no environment
    // variable exists: KPM may temporarily override only its own task.
    if (!explicit_dynamic) omp_set_dynamic(1);
    omp_set_num_threads(1);
    const int previous = omp_get_max_threads(), dynamic = omp_get_dynamic();
    const int active = omp_get_max_active_levels(), nested = child_limit();
    for (int repeat=0; repeat<2; ++repeat) {
      {
        kpm::ThreadScope scope(4,true);
        require(omp_get_max_threads()==std::min(expected,omp_get_thread_limit()),"wrong KPM budget");
        require(child_limit()==nested,"nested thread list changed inside KPM");
        require(omp_get_max_active_levels()==active,"active levels changed");
        if (explicit_dynamic)
          require(omp_get_dynamic()==dynamic,"explicit dynamic policy ignored");
        else require(!omp_get_dynamic(),"KPM default dynamic team policy not applied");
      }
      require(omp_get_max_threads()==previous,"caller thread limit leaked");
      require(omp_get_dynamic()==dynamic,"caller dynamic policy leaked");
      require(child_limit()==nested,"nested thread list leaked");
      require(omp_get_max_active_levels()==active,"active levels leaked");
    }
    try {
      kpm::ThreadScope scope(4,true);
      // Model the producer's temporary limit while worker queues are active.
      omp_set_num_threads(1);
      throw std::runtime_error("expected test exception");
    } catch (const std::runtime_error&) {}
    require(omp_get_max_threads()==previous && omp_get_dynamic()==dynamic,"exception restoration failed");
    {
      kpm::ThreadScope scope(4,false);
      require(omp_get_max_threads()==1 && !omp_get_dynamic(),"THREAD_SINGLE fallback not serial");
    }
    require(omp_get_max_threads()==previous && omp_get_dynamic()==dynamic,"serial fallback leaked");
    require(child_limit()==nested && omp_get_max_active_levels()==active,"serial fallback changed nesting");
    omp_set_num_threads(initial);
    omp_set_dynamic(initial_dynamic);
#else
    (void)expected;
    kpm::ThreadScope scope(4,false);
#endif
#ifdef __linux__
    if (affinity_known)
      require(sched_getaffinity(0,sizeof(affinity_after),&affinity_after)==0 &&
          CPU_EQUAL(&affinity_before,&affinity_after),"caller affinity changed");
#endif
    for (std::size_t i=0; i<sizeof(keys)/sizeof(*keys); ++i)
      require(before[i]==value(keys[i]),"process environment changed");
    std::cout << "PASS: scoped thread budget, normal/exception/serial restoration, environment and affinity\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
