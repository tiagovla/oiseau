// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/mesh/cell.hpp"

namespace oiseau::dg::detail {

/**
 * @brief Returns the nodal reference element type for a mesh cell kind.
 * @param kind Mesh cell kind to convert.
 * @return Matching nodal reference element type.
 * @throws std::invalid_argument If the cell kind is unsupported.
 */
inline nodal::RefElementType ref_type_for(mesh::CellKind kind) {
  switch (kind) {
  case mesh::CellKind::Interval:
    return nodal::RefElementType::Line;
  case mesh::CellKind::Triangle:
    return nodal::RefElementType::Triangle;
  case mesh::CellKind::Quadrilateral:
    return nodal::RefElementType::Quadrilateral;
  case mesh::CellKind::Tetrahedron:
    return nodal::RefElementType::Tetrahedron;
  case mesh::CellKind::Hexahedron:
    return nodal::RefElementType::Hexahedron;
  default:
    throw std::invalid_argument("Unsupported mesh cell kind for DG reference element");
  }
}

/// Reorders mesh connectivity to match the node order of the reference element.
inline std::vector<std::size_t> reference_ordered_vertices(
    mesh::CellType cell_type, std::span<const std::size_t> mesh_vertices) {
  if (cell_type == nullptr) throw std::invalid_argument("Mesh cell type cannot be null");
  if (mesh_vertices.size() != static_cast<std::size_t>(cell_type->num_sub_entities(0))) {
    throw std::invalid_argument("Cell connectivity does not match its cell type");
  }

  std::vector<std::size_t> vertices(mesh_vertices.begin(), mesh_vertices.end());
  const auto kind = cell_type->kind();
  if (kind == mesh::CellKind::Quadrilateral || kind == mesh::CellKind::Hexahedron) {
    // Tensor-product reference nodes vary in the last coordinate first.

    std::swap(vertices[2], vertices[3]);
    if (kind == mesh::CellKind::Hexahedron) std::swap(vertices[6], vertices[7]);
  }
  return vertices;
}

/// Reference coordinates of the corners in mesh-local order.
inline std::vector<std::array<double, 3>> reference_corners(mesh::CellType type) {
  const auto element = nodal::get_ref_element(ref_type_for(type->kind()), 1);
  const auto dimension = type->dimension();
  std::vector<std::size_t> indices(element->number_of_nodes());
  std::iota(indices.begin(), indices.end(), 0);
  const auto permutation = reference_ordered_vertices(type, indices);
  std::vector<std::array<double, 3>> points(indices.size());
  for (std::size_t i = 0; i < indices.size(); ++i) {
    std::copy_n(element->r().data() + i * dimension, dimension, points[permutation[i]].begin());
  }
  return points;
}

}  // namespace oiseau::dg::detail
