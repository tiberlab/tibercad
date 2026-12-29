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
 * \file GmpKGrid.cpp
 * \brief Generalized Monkhorst-Pack grids and symmetry reduction.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "GmpKGrid.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace kpm
{
namespace
{
  using Integer = std::int64_t;
  using Wide = __int128_t;
  using Index = std::array<Integer, 3>;
  using Matrix = std::array<Index, 3>;

  constexpr Matrix identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  constexpr Matrix inversion{{{-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}};

  Integer checked_integer(Wide value)
  {
    if (value < std::numeric_limits<Integer>::min() || value > std::numeric_limits<Integer>::max())
      throw std::runtime_error("Integer overflow in the GMP lattice search.");
    return static_cast<Integer>(value);
  }

  template <typename T, typename U>
  auto dot(const std::array<T, 3>& a, const std::array<U, 3>& b)
  {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  }

  template <typename T>
  std::array<T, 3> cross(const std::array<T, 3>& a, const std::array<T, 3>& b)
  {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]};
  }

  Matrix transpose(const Matrix& matrix)
  {
    Matrix result{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        result[i][j] = matrix[j][i];
    return result;
  }

  Matrix adjugate(const Matrix& matrix)
  {
    return transpose({cross(matrix[1], matrix[2]), cross(matrix[2], matrix[0]),
        cross(matrix[0], matrix[1])});
  }

  Matrix multiply(const Matrix& a, const Matrix& b)
  {
    Matrix result{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        result[i][j] = checked_integer(Wide(a[i][0]) * b[0][j] +
            Wide(a[i][1]) * b[1][j] + Wide(a[i][2]) * b[2][j]);
    return result;
  }

  Matrix unimodular_inverse(const Matrix& matrix)
  {
    Matrix result = adjugate(matrix);
    if (dot(matrix[0], cross(matrix[1], matrix[2])) < 0)
      for (auto& row : result)
        for (auto& value : row)
          value = -value;
    return result;
  }

  Coordinates combination(const Index& coefficients, const Lattice& cell)
  {
    Coordinates result{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        result[j] += coefficients[i] * cell[i][j];
    return result;
  }

  Coordinates wrap(Coordinates point)
  {
    for (auto& coordinate : point)
      coordinate -= std::floor(coordinate);
    return point;
  }

  Integer modulo(Integer value, Integer period)
  {
    value %= period;
    return value < 0 ? value + period : value;
  }

  // QR of the lattice vectors gives a triangular distance formula. Enumerate
  // all integer coefficients inside the sphere, including in a skew cell.
  Lattice triangular_basis(const Lattice& vectors, int dimension)
  {
    Lattice upper{}, orthogonal{};
    for (int j = 0; j < dimension; ++j)
    {
      Coordinates residual = vectors[j];
      for (int i = 0; i < j; ++i)
      {
        upper[i][j] = dot(orthogonal[i], residual);
        for (int axis = 0; axis < 3; ++axis)
          residual[axis] -= upper[i][j] * orthogonal[i][axis];
      }
      upper[j][j] = std::sqrt(dot(residual, residual));
      if (!(upper[j][j] > 0) || !std::isfinite(upper[j][j]))
        throw std::runtime_error("GMP requires independent, finite lattice vectors.");
      for (int axis = 0; axis < 3; ++axis)
        orthogonal[j][axis] = residual[axis] / upper[j][j];
    }
    return upper;
  }

  template <typename Visit>
  void lattice_sphere(const Lattice& upper, int dimension, double& radius_squared, Visit visit)
  {
    Index coefficients{};
    const auto enumerate = [&](auto&& recurse, int i, double partial) -> void
    {
      if (i < 0)
      {
        visit(coefficients, partial);
        return;
      }

      const double roundoff = 64 * std::numeric_limits<double>::epsilon() * radius_squared;
      if (partial > radius_squared + roundoff)
        return;
      double projection = 0.0;
      for (int j = i + 1; j < dimension; ++j)
        projection += upper[i][j] * coefficients[j];
      const double radius = std::sqrt(std::max(0.0, radius_squared + roundoff - partial));
      const double lower = std::ceil((-radius - projection) / upper[i][i]);
      const double higher = std::floor((radius - projection) / upper[i][i]);
      if (lower > higher)
        return;
      if (std::abs(lower) >= double(std::numeric_limits<Integer>::max()) ||
          std::abs(higher) >= double(std::numeric_limits<Integer>::max()))
        throw std::runtime_error("GMP lattice basis is too ill-conditioned.");
      for (Integer n = static_cast<Integer>(lower); n <= static_cast<Integer>(higher); ++n)
      {
        const double component = projection + upper[i][i] * n;
        const double distance = partial + component * component;
        if (distance > radius_squared + roundoff)
          continue;
        coefficients[i] = n;
        recurse(recurse, i - 1, distance);
      }
    };
    enumerate(enumerate, dimension - 1, 0.0);
  }

  double shortest_distance(const Lattice& vectors, int dimension)
  {
    double best = dot(vectors[0], vectors[0]);
    for (int i = 1; i < dimension; ++i)
      best = std::min(best, dot(vectors[i], vectors[i]));
    const auto basis = triangular_basis(vectors, dimension);
    lattice_sphere(basis, dimension, best, [&](const Index& vector, double length_squared)
    {
      if (vector != Index{})
        best = std::min(best, length_squared);
    });
    return std::sqrt(best);
  }

  // A fractional column rotation is a lattice symmetry when its three columns
  // reproduce the Gram matrix and have determinant +/-1.
  std::vector<Matrix> lattice_rotations(const Lattice& cell, double tolerance)
  {
    const auto upper = triangular_basis(cell, 3);
    std::array<std::vector<Index>, 3> columns;
    const auto same_dot = [&](const Coordinates& a, const Coordinates& b, int i, int j)
    {
      const double scale = std::sqrt(dot(cell[i], cell[i])) + std::sqrt(dot(cell[j], cell[j]));
      return std::abs(dot(a, b) - dot(cell[i], cell[j])) <= tolerance * scale;
    };
    for (int i = 0; i < 3; ++i)
    {
      const double radius = std::sqrt(dot(cell[i], cell[i])) + tolerance;
      double bound = radius * radius;
      lattice_sphere(upper, 3, bound, [&](const Index& vector, double)
      {
        const auto candidate = combination(vector, cell);
        if (vector != Index{} && same_dot(candidate, candidate, i, i))
          columns[i].push_back(vector);
      });
    }

    std::vector<Matrix> rotations;
    for (const auto& a : columns[0])
      for (const auto& b : columns[1])
      {
        const auto v = combination(a, cell);
        const auto w = combination(b, cell);
        if (!same_dot(v, w, 0, 1))
          continue;
        const auto normal = cross(a, b);
        for (const auto& c : columns[2])
        {
          if (std::abs(dot(normal, c)) != 1)
            continue;
          const auto z = combination(c, cell);
          if (same_dot(v, z, 0, 2) && same_dot(w, z, 1, 2))
            rotations.push_back(transpose({a, b, c}));
        }
      }
    return rotations;
  }

  std::vector<Matrix> grid_symmetry(const Lattice& cell, const std::vector<Site>& sites,
      double volume, const GmpOptions& options)
  {
    const bool crystal = options.symmetry == GridSymmetry::crystal ||
        options.symmetry == GridSymmetry::crystal_and_time_reversal;
    const bool time_reversal = options.symmetry == GridSymmetry::time_reversal ||
        options.symmetry == GridSymmetry::crystal_and_time_reversal;
    std::vector<Matrix> rotations{identity};
    if (crystal)
    {
      if (sites.empty())
        throw std::runtime_error("GMP crystal symmetry requires atomic sites.");
      const double tolerance = options.symmetry_tolerance;
      Lattice dual{cross(cell[1], cell[2]), cross(cell[2], cell[0]), cross(cell[0], cell[1])};
      for (auto& vector : dual)
        for (auto& component : vector)
          component /= volume;
      std::map<int, std::vector<Coordinates>> motif;
      for (const auto& site : sites)
      {
        if (std::any_of(site.position.begin(), site.position.end(),
            [](double value) { return !std::isfinite(value); }))
          throw std::runtime_error("GMP requires finite atomic positions.");
        motif[site.type].push_back(wrap({dot(dual[0], site.position), dot(dual[1], site.position),
            dot(dual[2], site.position)}));
      }
      for (auto& entry : motif)
        std::sort(entry.second.begin(), entry.second.end());
      const auto& anchors = std::min_element(motif.begin(), motif.end(), [](const auto& a, const auto& b)
      {
        return a.second.size() < b.second.size();
      })->second;

      const double tolerance_squared = tolerance * tolerance;
      const double fractional_tolerance = tolerance * std::sqrt(dot(dual[0], dual[0]));
      const auto matches = [&](const std::vector<Coordinates>& positions, const Coordinates& point)
      {
        for (int image = -1; image <= 1; ++image)
        {
          const double x = point[0] + image;
          const auto begin = std::lower_bound(positions.begin(), positions.end(),
              Coordinates{x - fractional_tolerance, -1.0, -1.0});
          for (auto it = begin; it != positions.end() && (*it)[0] <= x + fractional_tolerance; ++it)
          {
            Coordinates difference{};
            for (int i = 0; i < 3; ++i)
            {
              const double delta = point[i] - (*it)[i];
              for (int axis = 0; axis < 3; ++axis)
                difference[axis] += (delta - std::round(delta)) * cell[i][axis];
            }
            if (dot(difference, difference) <= tolerance_squared)
              return true;
          }
        }
        return false;
      };

      for (const auto& rotation : lattice_rotations(cell, tolerance))
      {
        if (rotation == identity)
          continue;
        const auto rotated = [&](const Coordinates& point)
        {
          return Coordinates{dot(rotation[0], point), dot(rotation[1], point),
              dot(rotation[2], point)};
        };
        const Coordinates origin = rotated(anchors.front());
        // A space-group translation must take the anchor onto a site of the
        // same type. Check the same translation for all other decorated sites.
        for (const auto& target : anchors)
        {
          bool valid = true;
          for (const auto& entry : motif)
          {
            for (const auto& from : entry.second)
            {
              auto point = rotated(from);
              for (int i = 0; i < 3; ++i)
                point[i] += target[i] - origin[i];
              if (!matches(entry.second, wrap(point)))
              {
                valid = false;
                break;
              }
            }
            if (!valid)
              break;
          }
          if (valid)
          {
            rotations.push_back(rotation);
            break;
          }
        }
      }
    }

    if (time_reversal)
    {
      const auto spatial_rotations = rotations;
      for (const auto& operation : spatial_rotations)
        rotations.push_back(multiply(inversion, operation));
    }
    std::sort(rotations.begin(), rotations.end());
    rotations.erase(std::unique(rotations.begin(), rotations.end()), rotations.end());
    for (const auto& a : rotations)
      for (const auto& b : rotations)
        if (!std::binary_search(rotations.begin(), rotations.end(), multiply(a, b)))
          throw std::runtime_error("GMP detected an inconsistent symmetry group. Check symmetry_tolerance.");
    return rotations;
  }

  // Find a primitive basis whose first two vectors span the plane normal
  // to a rotation axis. A unimodular basis change also works for centered
  // lattices where the original primitive vectors do not lie in that plane.
  Matrix plane_basis(Index normal)
  {
    Matrix basis = identity;
    for (int i = 0; i < 2; ++i)
    {
      Integer a = normal[i], b = normal[2];
      if (a == 0 && b == 0)
        continue;
      Integer x = 1, y = 0, u = 0, v = 1;
      while (b != 0)
      {
        const Integer quotient = a / b;
        const Integer remainder = a % b;
        a = b;
        b = remainder;
        const Integer next_x = x - quotient * u;
        const Integer next_y = y - quotient * v;
        x = u;
        y = v;
        u = next_x;
        v = next_y;
      }
      for (auto& row : basis)
      {
        const Integer first = row[i], last = row[2];
        row[i] = (normal[2] / a) * first - (normal[i] / a) * last;
        row[2] = x * first + y * last;
      }
      normal[i] = 0;
      normal[2] = a;
    }
    if (normal[2] < 0)
      for (auto& row : basis)
        row[2] = -row[2];
    return basis;
  }

  struct Stacking
  {
    Matrix basis;
    Integer denominator;
    Index projection;
  };

  std::optional<Stacking> stacking_basis(const std::vector<Matrix>& rotations)
  {
    std::optional<Stacking> best;
    for (const auto& operation : rotations)
    {
      if (operation == identity || dot(operation[0], cross(operation[1], operation[2])) != 1)
        continue;
      Matrix difference = transpose(operation);
      for (int i = 0; i < 3; ++i)
        --difference[i][i];
      Index normal = cross(difference[0], difference[1]);
      if (normal == Index{})
        normal = cross(difference[0], difference[2]);
      if (normal == Index{})
        normal = cross(difference[1], difference[2]);
      if (normal == Index{})
        continue;
      const auto basis = plane_basis(normal);
      const auto rotation = multiply(multiply(unimodular_inverse(basis), operation), basis);

      // (R_parallel - I) times the in-plane projection of a3 is the
      // in-plane coefficient vector of (R - I) a3.
      const Integer a = rotation[0][0] - 1, b = rotation[0][1];
      const Integer c = rotation[1][0], d = rotation[1][1] - 1;
      const Integer determinant = a * d - b * c;
      const Integer denominator = std::abs(determinant);
      if (denominator == 0 || denominator > 4 || (best && denominator >= best->denominator))
        continue;
      const Integer sign = determinant > 0 ? 1 : -1;
      best = Stacking{basis, denominator,
          {sign * (d * rotation[0][2] - b * rotation[1][2]),
           sign * (a * rotation[1][2] - c * rotation[0][2]), 0}};
    }
    return best;
  }

  std::vector<Integer> divisors(Integer size)
  {
    std::vector<Integer> result;
    for (Integer factor = 1; factor <= size / factor; ++factor)
      if (size % factor == 0)
      {
        result.push_back(factor);
        if (factor != size / factor)
          result.push_back(size / factor);
      }
    std::sort(result.begin(), result.end());
    return result;
  }

  bool preserves_plane(const Matrix& rotation, Integer a, Integer b, Integer c)
  {
    if (rotation[2][0] != 0 || rotation[2][1] != 0)
      return true; // This rotation is checked on the complete lattice.
    const std::array<Index, 2> generators{{{a, 0, 0}, {b, c, 0}}};
    for (const auto& generator : generators)
    {
      const Integer y = dot(rotation[1], generator);
      if (y % c != 0 || (dot(rotation[0], generator) - y / c * b) % a != 0)
        return false;
    }
    return true;
  }

  // Wang et al. (2021), Sec. 2.3. First enumerate planar HNFs. If a
  // rotation axis is available, only finitely many relative layer shifts
  // are allowed. Otherwise enumerate the last row of the HNF directly.
  template <typename Visit>
  void enumerate_lattices(Integer size, const Lattice& cell, const std::vector<Matrix>& rotations,
      const std::optional<Stacking>& stacking, double min_distance, Visit visit)
  {
    double layer_period = 0.0;
    if (stacking)
    {
      const auto vertical = combination({-stacking->projection[0], -stacking->projection[1],
          stacking->denominator}, cell);
      layer_period = std::sqrt(dot(vertical, vertical));
    }
    for (const Integer layers : divisors(size))
    {
      // After denominator layers the accumulated lateral shift is a planar
      // lattice vector, leaving a repeat distance that bounds the shortest vector from above.
      if (stacking && layers * layer_period < min_distance)
        continue;
      const Integer area = size / layers;
      for (const Integer a : divisors(area))
      {
        if (a * std::sqrt(dot(cell[0], cell[0])) < min_distance)
          continue;
        const Integer c = area / a;
        for (Integer b = 0; b < a; ++b)
        {
          Matrix h{{{a, 0, 0}, {b, c, 0}, {0, 0, layers}}};
          if (stacking && std::any_of(rotations.begin(), rotations.end(), [&](const Matrix& op)
              { return !preserves_plane(op, a, b, c); }))
            continue;
          Lattice vectors{combination(h[0], cell), combination(h[1], cell), {}};
          if (min_distance > 0 && shortest_distance(vectors, 2) < min_distance)
            continue;
          if (stacking)
          {
            const Integer denominator = stacking->denominator;
            for (Integer i = 0; i < denominator; ++i)
              for (Integer j = 0; j < denominator; ++j)
              {
                // In-plane shift is (i, j)/denominator in the planar
                // superlattice basis. Express it in the parent basis.
                const Integer x = a * i + b * j - layers * stacking->projection[0];
                const Integer y = c * j - layers * stacking->projection[1];
                if (x % denominator != 0 || y % denominator != 0)
                  continue;
                const Integer e = modulo(y / denominator, c);
                const Integer d = modulo(x / denominator - ((y / denominator - e) / c) * b, a);
                h[2] = {d, e, layers};
                visit(h, vectors);
              }
          }
          else
          {
            for (Integer e = 0; e < c; ++e)
              for (Integer d = 0; d < a; ++d)
              {
                h[2] = {d, e, layers};
                visit(h, vectors);
              }
          }
        }
      }
    }
  }

  std::optional<std::vector<Matrix>> reciprocal_operations(const Matrix& h, Integer size,
      const std::vector<Matrix>& rotations)
  {
    std::vector<Matrix> operations;
    const auto inverse_numerator = adjugate(h);
    for (const auto& rotation : rotations)
    {
      // For k = H^-1 n, the reciprocal action on n is H R^-T H^-1.
      const auto left = multiply(h, rotation);
      Matrix op{};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        {
          const Wide numerator = Wide(left[i][0]) * inverse_numerator[0][j] +
              Wide(left[i][1]) * inverse_numerator[1][j] +
              Wide(left[i][2]) * inverse_numerator[2][j];
          if (numerator % size != 0)
            return std::nullopt;
          op[i][j] = checked_integer(numerator / size);
        }
      operations.push_back(op);
    }
    return operations;
  }

  Index coordinates(Integer index, const Matrix& h)
  {
    return {index % h[0][0], index / h[0][0] % h[1][1], index / (h[0][0] * h[1][1])};
  }

  Integer periodic_index(std::array<Wide, 3> point, const Matrix& h)
  {
    // Translation by a primitive reciprocal vector adds a column of H.
    for (int j = 0; j < 3; ++j)
    {
      Wide remainder = point[j] % h[j][j];
      if (remainder < 0)
        remainder += h[j][j];
      const Wide quotient = (point[j] - remainder) / h[j][j];
      point[j] = remainder;
      for (int i = j + 1; i < 3; ++i)
        point[i] -= quotient * h[i][j];
    }
    return point[0] + h[0][0] * (point[1] + h[1][1] * point[2]);
  }

  struct Orbit
  {
    std::vector<int> weights;
    int count = 0;
  };

  std::optional<Orbit> reduce_grid(const Matrix& h, Integer size, const Index& half_shift,
      const std::vector<Matrix>& operations, int limit,
      std::vector<std::size_t>* representatives = nullptr)
  {
    std::vector<Index> offsets;
    for (const auto& op : operations)
    {
      Index offset{};
      for (int i = 0; i < 3; ++i)
      {
        const Integer difference = dot(op[i], half_shift) - half_shift[i];
        if (difference % 2 != 0)
          return std::nullopt;
        offset[i] = difference / 2;
      }
      offsets.push_back(offset);
    }

    if (representatives != nullptr)
      representatives->resize(size);
    Orbit orbit{std::vector<int>(size, -1), 0};
    for (Integer i = 0; i < size; ++i)
    {
      if (orbit.weights[i] >= 0)
        continue;
      if (orbit.count == limit)
        return std::nullopt;
      ++orbit.count;
      const auto point = coordinates(i, h);
      int multiplicity = 0;
      for (std::size_t j = 0; j < operations.size(); ++j)
      {
        std::array<Wide, 3> image{};
        for (int axis = 0; axis < 3; ++axis)
        {
          const auto& row = operations[j][axis];
          image[axis] = Wide(row[0]) * point[0] + Wide(row[1]) * point[1] +
              Wide(row[2]) * point[2] + offsets[j][axis];
        }
        const auto index = periodic_index(image, h);
        auto& weight = orbit.weights[index];
        if (weight < 0)
        {
          weight = 0;
          if (representatives != nullptr)
            (*representatives)[index] = i;
          ++multiplicity;
        }
      }
      orbit.weights[i] = multiplicity;
    }
    return orbit;
  }

  std::vector<GmpTetrahedron> tetrahedralize_grid(const Matrix& h, const Matrix& to_input,
      const Lattice& cell, const std::vector<std::size_t>& representatives)
  {
    // Drop the common reciprocal scale when comparing physical diagonal lengths.
    const Lattice dual{cross(cell[1], cell[2]), cross(cell[2], cell[0]),
        cross(cell[0], cell[1])};
    Lattice steps{};
    for (int axis = 0; axis < 3; ++axis)
      steps[axis] = combination({to_input[0][axis], to_input[1][axis], to_input[2][axis]}, dual);

    int start = 0;
    double shortest = std::numeric_limits<double>::infinity();
    for (int corner = 0; corner < 4; ++corner)
    {
      Coordinates diagonal{};
      for (int axis = 0; axis < 3; ++axis)
      {
        const double sign = (corner & (1 << axis)) ? -1.0 : 1.0;
        for (int component = 0; component < 3; ++component)
          diagonal[component] += sign * steps[axis][component];
      }
      const double length_squared = dot(diagonal, diagonal);
      if (length_squared < shortest)
      {
        shortest = length_squared;
        start = corner;
      }
    }

    // Use the same six-tetrahedron split in every translated cell. Wrap vertices
    // on the reciprocal torus before replacing them by symmetry representatives.
    std::map<std::array<std::size_t, 4>, std::size_t> multiplicities;
    for (std::size_t i = 0; i < representatives.size(); ++i)
    {
      const auto base = coordinates(i, h);
      std::array<std::size_t, 8> corners{};
      for (int corner = 0; corner < 8; ++corner)
      {
        std::array<Wide, 3> point{};
        for (int axis = 0; axis < 3; ++axis)
          point[axis] = base[axis] + ((corner >> axis) & 1);
        corners[corner] = representatives[periodic_index(point, h)];
      }

      std::array<int, 3> axes{1, 2, 4};
      do
      {
        std::array<std::size_t, 4> vertices{corners[start], corners[start ^ axes[0]],
            corners[start ^ (axes[0] | axes[1])], corners[start ^ 7]};
        // Scalar DOS is invariant under relabeling the vertices.
        std::sort(vertices.begin(), vertices.end());
        ++multiplicities[vertices];
      }
      while (std::next_permutation(axes.begin(), axes.end()));
    }

    std::vector<GmpTetrahedron> tetrahedra;
    tetrahedra.reserve(multiplicities.size());
    for (const auto& entry : multiplicities)
      tetrahedra.push_back({entry.first, entry.second});
    return tetrahedra;
  }
}

GmpGrid
make_gmp_grid(const Lattice& cell, const std::vector<Site>& sites, const GmpOptions& options,
    bool with_tetrahedra)
{
  const double volume = dot(cell[0], cross(cell[1], cell[2]));
  if (!std::isfinite(volume) || volume == 0.0)
    throw std::runtime_error("GMP requires a nondegenerate 3D periodic cell.");
  if (!std::isfinite(options.min_distance) || options.min_distance < 0 ||
      options.min_total_kpoints < 1 || !std::isfinite(options.symmetry_tolerance) ||
      options.symmetry_tolerance <= 0)
    throw std::runtime_error("Invalid GMP distance, minimum point count or symmetry tolerance.");

  const auto symmetry = grid_symmetry(cell, sites, volume, options);
  const auto stacking = stacking_basis(symmetry);
  const auto basis = stacking ? stacking->basis : identity;
  const auto inverse_basis = unimodular_inverse(basis);
  const auto lattice_basis = transpose(basis);
  const Lattice search_cell{combination(lattice_basis[0], cell),
      combination(lattice_basis[1], cell), combination(lattice_basis[2], cell)};
  std::vector<Matrix> direct_rotations, reciprocal_rotations;
  for (const auto& op : symmetry)
  {
    const auto rotation = multiply(multiply(inverse_basis, op), basis);
    direct_rotations.push_back(rotation);
    reciprocal_rotations.push_back(transpose(unimodular_inverse(rotation)));
  }

  // FCC sphere packing gives a lower bound on the determinant. An orbit
  // can have at most |G| points, giving an upper bound once a grid is found.
  const double packing_bound = std::floor(std::pow(options.min_distance, 3) /
      (std::sqrt(2.0) * std::abs(volume)));
  constexpr Integer max_size = std::numeric_limits<int>::max();
  if (!std::isfinite(packing_bound) || packing_bound > max_size)
    throw std::runtime_error("GMP density exceeds the supported number of k-points.");
  const Integer lower = std::max<Integer>(options.min_total_kpoints, packing_bound);
  Integer upper = max_size;
  Integer best_size = 0;
  int best_count = std::numeric_limits<int>::max();
  double best_distance = 0;
  Matrix best_h{};
  Index best_shift{};
  std::vector<int> best_weights;

  const double required_distance = options.min_distance * (1.0 - 1e-12);
  for (Integer size = lower; size <= upper; ++size)
  {
    enumerate_lattices(size, search_cell, direct_rotations, stacking, required_distance,
        [&](const Matrix& h, Lattice vectors)
    {
      const auto operations = reciprocal_operations(h, size, reciprocal_rotations);
      if (!operations)
        return;
      vectors[2] = combination(h[2], search_cell);
      const double distance = shortest_distance(vectors, 3);
      if (distance < required_distance)
        return;
      const double tolerance = 1e-12 * std::max(distance, best_distance);

      for (int bits = 0; bits < (options.auto_shift ? 8 : 1); ++bits)
      {
        const Index half_shift{bits & 1, (bits >> 1) & 1, (bits >> 2) & 1};
        auto orbit = reduce_grid(h, size, half_shift, *operations, best_count);
        if (!orbit)
          continue;
        if (orbit->count == best_count &&
            (distance < best_distance - tolerance ||
             (std::abs(distance - best_distance) <= tolerance && size <= best_size)))
          continue;
        best_count = orbit->count;
        best_size = size;
        best_distance = distance;
        best_h = h;
        best_shift = half_shift;
        best_weights = std::move(orbit->weights);
        upper = std::min(max_size, Integer(best_count) * Integer(symmetry.size()));
      }
    });
  }
  if (best_weights.empty())
    throw std::runtime_error("No GMP grid satisfies the requested sampling constraints.");

  GmpGrid grid{{}, best_distance, best_count, static_cast<int>(symmetry.size()), best_shift != Index{}, {}};
  grid.points.reserve(best_size);
  const auto to_input = multiply(transpose(inverse_basis), adjugate(best_h));
  const Integer denominator = 2 * best_size;
  for (Integer i = 0; i < best_size; ++i)
  {
    const auto point = coordinates(i, best_h);
    Coordinates fractional{};
    for (int j = 0; j < 3; ++j)
    {
      Wide numerator = 0;
      for (int axis = 0; axis < 3; ++axis)
        numerator += Wide(to_input[j][axis]) * (2 * point[axis] + best_shift[axis]);
      Integer remainder = modulo(numerator % denominator, denominator);
      if (remainder >= best_size)
        remainder -= denominator;
      fractional[j] = double(remainder) / denominator;
    }
    grid.points.push_back({fractional, best_weights[i]});
  }
  if (with_tetrahedra)
  {
    const auto operations = reciprocal_operations(best_h, best_size, reciprocal_rotations);
    std::vector<std::size_t> representatives;
    if (!operations || !reduce_grid(best_h, best_size, best_shift, *operations, best_count,
        &representatives))
      throw std::runtime_error("Cannot recover GMP orbit representatives for tetrahedron integration.");
    grid.tetrahedra = tetrahedralize_grid(best_h, to_input, cell, representatives);
  }
  return grid;
}
}
