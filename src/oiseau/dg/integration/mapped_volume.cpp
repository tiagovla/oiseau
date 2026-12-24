// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/integration/mapped_volume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/integration/quadrature.hpp"

namespace oiseau::dg::detail {

Integration::MappedVolume make_mapped_volume(const Geometry::CellGeometry& geometry,
                                             const nodal::RefElement& element,
                                             const Integration::ReferenceRule& reference) {
  using Matrix = Integration::Matrix;
  const auto dimension = geometry.dimension();
  const auto solution_order = static_cast<std::uint64_t>(element.order());
  const auto geometry_order = static_cast<std::uint64_t>(geometry.order());
  if (geometry_order == 0) throw std::invalid_argument("Geometry order must be positive");
  const bool tensor = geometry.kind() == mesh::CellKind::Interval ||
                      geometry.kind() == mesh::CellKind::Quadrilateral ||
                      geometry.kind() == mesh::CellKind::Hexahedron;
  // The mass integrand has degree 2p+d(g-1) on simplices and 2p+dg-1 on tensor cells.
  const auto degree = 2 * solution_order +
                      (tensor ? dimension * geometry_order - 1 : dimension * (geometry_order - 1));
  if (degree > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("Polynomial order is too large for mapped volume quadrature");
  }

  auto quadrature = make_volume_quadrature(geometry.kind(), static_cast<int>(degree));
  const auto values = xt::linalg::dot(element.vandermonde(quadrature.nodes), element.inv_v());
  const std::array derivatives{&reference.derivative_r, &reference.derivative_s,
                               &reference.derivative_t};
  std::array<Matrix, 3> gradients, physical_gradients;
  for (std::size_t d = 0; d < dimension; ++d) {
    gradients[d] = xt::linalg::dot(values, *derivatives[d]);
    physical_gradients[d] = xt::zeros<double>(values.shape());
  }

  Matrix weighted_values = values;
  for (std::size_t q = 0; q < quadrature.weights.size(); ++q) {
    std::array<double, 3> point{};
    std::copy_n(quadrature.nodes.data() + q * dimension, dimension, point.begin());
    const auto metrics = geometry.evaluate(point);
    const auto weight = quadrature.weights(q) * std::abs(metrics.determinant);
    for (std::size_t node = 0; node < values.shape()[1]; ++node) {
      weighted_values(q, node) *= weight;
      for (std::size_t i = 0; i < dimension; ++i) {
        for (std::size_t j = 0; j < dimension; ++j) {
          physical_gradients[i](q, node) +=
              metrics.inverse_jacobian[3 * j + i] * gradients[j](q, node);
        }
      }
    }
  }

  Integration::MappedVolume volume;
  volume.mass = xt::linalg::dot(xt::transpose(values), weighted_values);
  volume.inverse_mass = xt::linalg::inv(volume.mass);
  for (std::size_t d = 0; d < dimension; ++d) {
    volume.stiffness[d] = xt::linalg::dot(xt::transpose(physical_gradients[d]), weighted_values);
    volume.derivative[d] = xt::linalg::dot(volume.inverse_mass, xt::transpose(volume.stiffness[d]));
  }
  return volume;
}

}  // namespace oiseau::dg::detail
