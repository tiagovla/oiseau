// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once
#include <cstddef>
#include <initializer_list>
#include <span>
#include <vector>

namespace oiseau::mesh {
/// Mesh coordinates and optional geometry node connectivity.
class Geometry {
 public:
  Geometry();
  /// Optional geometry connectivity in equispaced local x-fastest order, then y and z.
  /// Empty rows use the cell corners from Topology. Include rows for boundary tags.
  Geometry(std::vector<double>&& x, unsigned dim,
           std::vector<std::vector<std::size_t>> cell_nodes = {});
  /// Geometry node indices for each cell.
  std::span<const std::vector<std::size_t>> cell_nodes() const { return m_cell_nodes; }
  /// Build from points of equal coordinate dimension.
  explicit Geometry(std::initializer_list<std::initializer_list<double>> points);
  /// Take ownership of the geometry arrays.
  Geometry(Geometry&&) = default;
  /// Copy coordinates and cell nodes.
  Geometry(const Geometry&) = default;
  /// Transfer geometry storage.
  Geometry& operator=(Geometry&&) = default;
  /// Replace coordinates and cell nodes with a copy.
  Geometry& operator=(const Geometry&) = default;
  ~Geometry();

  /// Access flat coordinates in point order.
  std::span<double> x();
  /// View flat coordinates in point order.
  std::span<const double> x() const;
  /// Access the coordinates of point `pos`.
  std::span<double> x_at(std::size_t pos);
  /// Number of coordinates per point.
  unsigned dim() const;

 private:
  std::vector<double> m_x;
  unsigned m_dim = 3;
  std::vector<std::vector<std::size_t>> m_cell_nodes;
};
}  // namespace oiseau::mesh
