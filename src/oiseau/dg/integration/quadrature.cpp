// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/integration/quadrature.hpp"

#include <limits>
#include <stdexcept>
#include <utility>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/geometry/face_mapping.hpp"
#include "oiseau/utils/integration.hpp"

namespace oiseau::dg::detail {
namespace {
using Matrix = xt::xarray<double>;
using Point = std::array<double, 3>;

QuadratureRule make_tetrahedron_quadrature(int degree) {
  const auto order = static_cast<unsigned>(degree / 2);
  const auto [r, wr] = utils::integration::jacobi_gq(order, 2.0, 0.0);
  const auto [s, ws] = utils::integration::jacobi_gq(order, 1.0, 0.0);
  const auto [t, wt] = utils::integration::jacobi_gq(order, 0.0, 0.0);
  const auto n = r.size();
  const auto count = n * n * n;
  Matrix nodes = Matrix::from_shape({count, std::size_t{3}});
  Matrix weights = Matrix::from_shape({count});
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      for (std::size_t k = 0; k < n; ++k) {
        const auto q = (i * n + j) * n + k;
        nodes(q, 0) = r(i);
        nodes(q, 1) = -1.0 + 0.5 * (1.0 - r(i)) * (1.0 + s(j));
        nodes(q, 2) = -1.0 + 0.25 * (1.0 - r(i)) * (1.0 - s(j)) * (1.0 + t(k));
        weights(q) = wr(i) * ws(j) * wt(k) / 8.0;
      }
    }
  }
  return {.nodes = std::move(nodes), .weights = std::move(weights)};
}

QuadratureRule tensor_quadrature(std::size_t dimension, int degree) {
  const auto [nodes, weights] = utils::integration::quadrature(degree);
  const auto n = nodes.size();
  const auto count = dimension == 2 ? n * n : n * n * n;
  Matrix points = Matrix::from_shape({count, dimension});
  Matrix products = xt::ones<double>({count});
  for (std::size_t q = 0; q < count; ++q) {
    auto index = q;
    for (std::size_t axis = dimension; axis > 0; --axis) {
      points(q, axis - 1) = nodes(index % n);
      products(q) *= weights(index % n);
      index /= n;
    }
  }
  return {.nodes = std::move(points), .weights = std::move(products)};
}

}  // namespace

QuadratureRule make_face_quadrature(mesh::CellKind face_kind, unsigned order) {
  using mesh::CellKind;
  if (face_kind == CellKind::Point) {
    return {.nodes = Matrix::from_shape({1, 0}), .weights = Matrix{1.0}};
  }
  if (order > (static_cast<unsigned>(std::numeric_limits<int>::max()) - 2U) / 2U) {
    throw std::invalid_argument("Polynomial order is too large for DG face quadrature");
  }
  const auto degree = static_cast<int>(2U * order + 1U);
  if (face_kind != CellKind::Triangle && face_kind != CellKind::Interval &&
      face_kind != CellKind::Quadrilateral) {
    throw std::logic_error("Integration does not support this face shape");
  }
  return make_volume_quadrature(face_kind, degree);
}

std::array<double, 4> corner_weights(std::size_t corners, const Matrix& nodes, std::size_t q) {
  return face_weights(corners, face_coordinates(corners, nodes, q));
}

Matrix face_points(std::span<const Point> cell_vertices, std::span<const int> face_vertices,
                   std::size_t dimension, const FacePermutation& permutation,
                   const Matrix& face_nodes) {
  if (face_vertices.size() == 1) return Matrix{cell_vertices[face_vertices.front()][0]};
  Matrix points = xt::zeros<double>({face_nodes.shape()[0], dimension});
  for (std::size_t q = 0; q < face_nodes.shape()[0]; ++q) {
    const auto weights = corner_weights(face_vertices.size(), face_nodes, q);
    for (std::size_t corner = 0; corner < face_vertices.size(); ++corner) {
      const auto& vertex = cell_vertices[face_vertices[permutation[corner]]];
      for (std::size_t reference_axis = 0; reference_axis < dimension; ++reference_axis) {
        points(q, reference_axis) += weights[corner] * vertex[reference_axis];
      }
    }
  }
  return points;
}

QuadratureRule make_volume_quadrature(mesh::CellKind kind, int degree) {
  if (kind == mesh::CellKind::Interval) {
    auto [nodes, weights] = utils::integration::quadrature(degree);
    return {.nodes = std::move(nodes), .weights = std::move(weights)};
  }
  if (kind == mesh::CellKind::Triangle) {
    auto [nodes, weights] = utils::integration::triangle_cubature(degree);
    return {.nodes = std::move(nodes), .weights = std::move(weights)};
  }
  if (kind == mesh::CellKind::Tetrahedron) return make_tetrahedron_quadrature(degree);
  if (kind == mesh::CellKind::Quadrilateral) return tensor_quadrature(2, degree);
  if (kind == mesh::CellKind::Hexahedron) return tensor_quadrature(3, degree);
  throw std::logic_error("Integration does not support this cell shape");
}

}  // namespace oiseau::dg::detail
