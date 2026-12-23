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
class Geometry {
 public:
  Geometry();
  /// Optional geometry connectivity in equispaced local x-fastest order, then y and z.
  /// Empty rows use the cell corners from Topology. Include rows for boundary tags.
  Geometry(std::vector<double>&& x, unsigned dim,
           std::vector<std::vector<std::size_t>> cell_nodes = {});
  std::span<const std::vector<std::size_t>> cell_nodes() const { return m_cell_nodes; }
  explicit Geometry(std::initializer_list<std::initializer_list<double>> points);
  Geometry(Geometry&&) = default;
  Geometry(const Geometry&) = default;
  Geometry& operator=(Geometry&&) = default;
  Geometry& operator=(const Geometry&) = default;
  ~Geometry();

  std::span<double> x();
  std::span<const double> x() const;
  std::span<double> x_at(std::size_t pos);
  unsigned dim() const;

 private:
  std::vector<double> m_x;
  unsigned m_dim = 3;
  std::vector<std::vector<std::size_t>> m_cell_nodes;
};
}  // namespace oiseau::mesh
