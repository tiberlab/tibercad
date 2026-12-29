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
 * \file KpmThreadScope.h
 * \brief Scoped OpenMP budgets and restoration of caller settings.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_THREAD_SCOPE_H
#define TC_KPM_THREAD_SCOPE_H

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cctype>
#include <cstdlib>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace kpm {
// Own only the current task's ICVs, not libMesh's scheduler, BLAS global
// settings, process environment or affinity. Declare before all solve workers,
// so they are joined before restoration on both normal and exceptional exits.
class ThreadScope {
 public:
  ThreadScope(int requested_threads, bool parallel_allowed) {
#ifdef _OPENMP
    _threads = omp_get_max_threads();
    _dynamic = omp_get_dynamic();
    int budget = _threads;
    if (!omp_in_parallel()) {
      budget = requested_threads;
      // Infer SLURM allocation only for KPM and only without an explicit user
      // thread setting. Never set OMP_NUM_THREADS in the process environment.
      if (!configured("OMP_NUM_THREADS") &&
          (configured("SLURM_JOB_ID") || configured("SLURM_JOBID"))) {
        const int allocated = positive_integer(std::getenv("SLURM_CPUS_PER_TASK"));
        if (allocated > 0) budget = allocated;
      }
    }
    budget = parallel_allowed ? std::min(budget, omp_get_thread_limit()) : 1;
    omp_set_num_threads(std::max(1, budget));
    if (!parallel_allowed || !configured("OMP_DYNAMIC")) omp_set_dynamic(0);
#else
    (void)requested_threads;
    (void)parallel_allowed;
#endif
  }
  ThreadScope(const ThreadScope&) = delete;
  ThreadScope& operator=(const ThreadScope&) = delete;
  ~ThreadScope() noexcept {
#ifdef _OPENMP
    // omp_set_num_threads changes only the first nthreads-var element:
    // nested OMP_NUM_THREADS lists and max-active-levels remain untouched.
    omp_set_num_threads(_threads);
    omp_set_dynamic(_dynamic);
#endif
  }
 private:
#ifdef _OPENMP
  static bool configured(const char* name) {
    const auto value = std::getenv(name);
    return value != nullptr && *value != '\0';
  }
  static int positive_integer(const char* value) {
    if (value == nullptr || *value == '\0') return 0;
    char* end = nullptr;
    errno = 0;
    const long count = std::strtol(value, &end, 10);
    if (errno || end == value || count < 1 || count > INT_MAX) return 0;
    while (std::isspace(static_cast<unsigned char>(*end))) ++end;
    return *end == '\0' ? static_cast<int>(count) : 0;
  }
  int _threads = 1, _dynamic = 0;
#endif
};
}
#endif
