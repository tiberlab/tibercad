// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

namespace kpm
{
// Welford accumulators for independent spectra at one k point.
class ProbeStats
{
  std::vector<double> mean, m2;
  int count = 0, consecutive = 0;
public:
  int streak() const { return consecutive; }

  std::vector<double> pack() const
  {
    auto state=mean;
    state.insert(state.end(),m2.begin(),m2.end());
    return state;
  }

  void restore(int probes, int passes, std::vector<double> state)
  {
    if (probes<2 || passes<0 || passes>2 || state.empty() || state.size()%2)
      throw std::invalid_argument("Invalid adaptive DOS restart");
    count=probes;
    consecutive=passes;
    const auto mid=state.begin()+state.size()/2;
    m2.assign(mid,state.end());
    state.resize(state.size()/2);
    mean.swap(state);
  }

  void add(const std::vector<double>& x)
  {
    if (!count) { mean.resize(x.size()); m2.resize(x.size()); }
    if (x.size() != mean.size()) throw std::invalid_argument("DOS grid changed");
    ++count;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
      const double delta = x[i] - mean[i];
      mean[i] += delta / count;
      m2[i] += delta * (x[i] - mean[i]);
      if (!std::isfinite(m2[i])) throw std::runtime_error("Invalid DOS variance");
    }
  }

  bool check(double absolute, double relative)
  {
    if (count < 2 || mean.empty()) return false;
    for (std::size_t i = 0; i < mean.size(); ++i)
      if (std::sqrt(m2[i] / count / (count-1)) > absolute + relative * std::abs(mean[i]))
      {
        consecutive = 0;
        return false;
      }
    return ++consecutive >= 3;
  }
};
}
