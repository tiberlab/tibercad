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
 * \file KpmObservables.h
 * \brief Reconstruction of observables from KPM moments.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_OBSERVABLES_H
#define TC_KPM_OBSERVABLES_H
#include "KpmOccupation.h"
#include <array>
#include <complex>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <utility>

namespace kpm
{
struct OccupationPoint { double mu = 0.0, temperature = 300.0; };
struct ElectronicIntegrals
{
  double population = 0.0, band_energy = 0.0, entropy = 0.0, susceptibility = 0.0;
  // entropy is S/k_B; susceptibility is dN/dmu in 1/eV, at fixed H.
};

// Integrate the same Jackson spectral measure as DOS, over the FULL scaling
// interval, independently of any plotted window or energy grid.
// Q_F = Tr[P F(H)] = sum_m c_m(F) g_m mu_m(P).
// See Weisse et al., Rev. Mod. Phys. 78, 275 (2006), Sec. II.D.2.
// This is a finite-resolution spectral functional, not a sharp Fermi projector.
class MomentFunctionals
{
 public:
  MomentFunctionals(int orders, double center, double half, const OccupationPoint& point, bool thermodynamics = true)
  {
    if (orders < 2 || orders > 65536 || !std::isfinite(center) ||
        !std::isfinite(half) || half <= 0 || !std::isfinite(point.mu) ||
        !std::isfinite(point.temperature) || point.temperature < 0)
      throw std::runtime_error("Invalid KPM moment-functional scale/order/occupation.");
    const double pi = occupation_detail::pi;
    std::vector<double> filling(orders+1), entropy(orders), derivative(orders);
    const double thermal = 8.617333262145e-5 * point.temperature;
    if (point.temperature > 0 && thermal == 0)
      throw std::runtime_error("Occupation temperature is below floating-point range.");
    if (thermal == 0)
    {
      // Exact cosine coefficients of the step: no grid can miss its boundary.
      const double x = (point.mu-center)/half;
      if (thermodynamics && (x == -1 || x == 1))
        throw std::runtime_error("Zero-temperature susceptibility is undefined at a KPM scaling endpoint.");
      if (x >= 1) filling[0] = 1;
      else if (x > -1)
      {
        const double theta = std::acos(x);
        filling[0] = std::acos(-x)/pi;
        for (int m=1; m<=orders; ++m)
          filling[m] = -2*std::sin(m*theta)/(pi*m);
        if (thermodynamics)
        {
          const double density_scale = 1/(pi*half*std::sqrt((1-x)*(1+x)));
          derivative[0] = density_scale;
          for (int m=1; m<orders; ++m) derivative[m] = 2*density_scale*std::cos(m*theta);
        }
      }
    }
    else
    {
      // Resolve both the retained polynomial orders and the thermal scale.
      // Compare coefficient quadratures, not a sampled DOS histogram.
      constexpr std::size_t limit = 1048576;
      const double needed = 16*half/thermal;
      if (!std::isfinite(needed) || needed > limit/2)
        throw std::runtime_error("Occupation thermal scale is too narrow for bounded KPM quadrature; use T=0 or increase temperature.");
      std::size_t samples = 256;
      while (samples < std::max<double>(2.0*(orders+1), needed)) samples *= 2;
      if (samples > limit/2)
        throw std::runtime_error("Too many moments for bounded KPM occupation quadrature.");
      const auto occupation = [&](double energy) { return occupation_detail::fermi(energy,point.mu,point.temperature); };
      const auto binary_entropy = [&](double energy)
      {
        const double x = std::abs((energy-point.mu)/thermal);
        if (!std::isfinite(x)) return 0.0;
        const double tail = std::exp(-x);
        return std::log1p(tail) + x*tail/(1+tail);
      };
      const auto response = [&](double energy)
      {
        const double tail = std::exp(-std::abs((energy-point.mu)/thermal));
        return tail/(1+tail)/(1+tail)/thermal;
      };
      auto f = occupation_detail::coefficients(samples,occupation,center,half);
      auto s = thermodynamics ? occupation_detail::coefficients(samples,binary_entropy,center,half) : std::vector<double>(orders);
      auto r = thermodynamics ? occupation_detail::coefficients(samples,response,center,half) : std::vector<double>(orders);
      bool converged = false;
      while (samples <= limit/2)
      {
        samples *= 2;
        auto ff = occupation_detail::coefficients(samples,occupation,center,half);
        auto ss = thermodynamics ? occupation_detail::coefficients(samples,binary_entropy,center,half) : std::vector<double>(orders);
        auto rr = thermodynamics ? occupation_detail::coefficients(samples,response,center,half) : std::vector<double>(orders);
        const auto agrees = [&](const std::vector<double>& a,const std::vector<double>& b,int count,double scale)
        {
          long double error = 0;
          for (int m=0; m<count; ++m) error += std::abs(a[m]-b[m]);
          return error <= 1e-11L*scale;
        };
        converged = agrees(f,ff,orders+1,1) && agrees(s,ss,orders,1) &&
            agrees(r,rr,orders,std::max(1.0,0.25/thermal));
        f=std::move(ff); s=std::move(ss); r=std::move(rr);
        if (converged) break;
      }
      if (!converged) throw std::runtime_error("KPM occupation coefficient quadrature did not converge.");
      std::copy_n(f.begin(),orders+1,filling.begin());
      std::copy_n(s.begin(),orders,entropy.begin());
      std::copy_n(r.begin(),orders,derivative.begin());
    }
    for (auto& c : _coefficients) c.resize(orders);
    for (int m=0; m<orders; ++m)
    {
      const double angle = pi*m/(orders+1.0);
      const double damping = ((orders-m+1)*std::cos(angle)+
          std::sin(angle)/std::tan(pi/(orders+1.0)))/(orders+1.0);
      // Multiplication by E=center+half*x in the Chebyshev basis. The
      // constant coefficient has half the multiplicity of the other terms.
      const double adjacent = m==0 ? 0.5*filling[1] :
          (m==1 ? filling[0]+0.5*filling[2] : 0.5*(filling[m-1]+filling[m+1]));
      _coefficients[0][m] = damping*filling[m];
      _coefficients[1][m] = damping*(center*filling[m]+half*adjacent);
      _coefficients[2][m] = damping*entropy[m];
      _coefficients[3][m] = damping*derivative[m];
    }
  }

  double population(const double* moments) const
  {
    long double value = 0;
    for (std::size_t m=0; m<_coefficients[0].size(); ++m)
    {
      if (!std::isfinite(moments[m])) throw std::runtime_error("Non-finite KPM population moment.");
      value += static_cast<long double>(_coefficients[0][m])*moments[m];
    }
    if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<double>::max())
      throw std::runtime_error("Non-finite KPM population integral.");
    return double(value);
  }

  ElectronicIntegrals evaluate(const double* moments) const
  {
    std::array<long double,4> values{};
    for (std::size_t m=0; m<_coefficients[0].size(); ++m)
    {
      if (!std::isfinite(moments[m])) throw std::runtime_error("Non-finite KPM functional moment.");
      for (int f=0; f<4; ++f) values[f] += static_cast<long double>(_coefficients[f][m])*moments[m];
    }
    for (auto value : values)
      if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<double>::max())
        throw std::runtime_error("Non-finite KPM moment integral.");
    return {double(values[0]),double(values[1]),double(values[2]),double(values[3])};
  }
 private:
  std::array<std::vector<double>,4> _coefficients;
};

// Chebyshev expansion of (E+i*eta-H)^-1; no Jackson damping.
// With |mu_m| <= mu_0, a geometric-series tail bounds truncation error.
// KITE CPGF convention: Braun & Schmitteckert, Phys. Rev. B 90, 165112 (2014).
class ResolventFunctional
{
 public:
  ResolventFunctional(int orders,double center,double half,double energy,double eta,double tolerance)
  {
    if (orders<2 || !std::isfinite(center) || !std::isfinite(half) || half<=0 ||
        !std::isfinite(energy) || !std::isfinite(eta) || eta<=0)
      throw std::runtime_error("Invalid Green-function scaling/broadening.");
    using Complex = std::complex<double>;
    const Complex z((energy-center)/half,eta/half);
    // For Im(z)>0 this branch has Im(s)>0, including Re(z)<0.
    const Complex s=std::sqrt(z-Complex(1))*std::sqrt(z+Complex(1));
    const Complex q=Complex(1)/(z+s); // Stable form of z-s, avoiding cancellation.
    const double r=std::abs(q);
    if (!(r<1) || !std::isfinite(r) || std::abs(s)==0)
      throw std::runtime_error("Green-function eta is below resolvable floating-point scale.");
    _tail_per_state=2*std::pow(r,orders)/(half*std::abs(s)*(1-r));
    // tolerance is relative to the operator-norm upper bound 1/eta,
    // NOT a pointwise relative error for G (which may be close to zero).
    if (!std::isfinite(_tail_per_state) || eta*_tail_per_state>tolerance)
      throw std::runtime_error("Green-function Chebyshev tail exceeds tolerance; increase Solver.num_moments or GreenFunction.eta.");
    _coefficients.resize(orders);
    Complex coefficient=Complex(1)/s/half;
    _coefficients[0]=coefficient;
    coefficient*=2.0;
    for (int m=1; m<orders; ++m)
    {
      coefficient*=q;
      _coefficients[m]=coefficient;
    }
  }
  std::complex<double> evaluate(const double* moments) const
  {
    std::complex<long double> result{};
    for (std::size_t m=0; m<_coefficients.size(); ++m)
    {
      if (!std::isfinite(moments[m])) throw std::runtime_error("Non-finite Green-function moment.");
      result+=std::complex<long double>(_coefficients[m])*static_cast<long double>(moments[m]);
    }
    if (!std::isfinite(result.real()) || !std::isfinite(result.imag()) ||
        std::abs(result.real())>std::numeric_limits<double>::max() ||
        std::abs(result.imag())>std::numeric_limits<double>::max())
      throw std::runtime_error("Non-finite reconstructed Green function.");
    return {double(result.real()),double(result.imag())};
  }
  double tail_bound(double mass) const { return mass*_tail_per_state; }
 private:
  std::vector<std::complex<double>> _coefficients;
  double _tail_per_state=0;
};

inline std::vector<MomentFunctionals> moment_functionals(int orders,double center,double half,
    const std::vector<OccupationPoint>& points, bool thermodynamics = true)
{
  std::vector<MomentFunctionals> result;
  result.reserve(points.size());
  for (const auto& point : points) result.emplace_back(orders,center,half,point,thermodynamics);
  return result;
}
}
#endif
