// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/region.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau::mesh {
class CellInput;

template <std::size_t Order, std::size_t Corners>
class LagrangeCell {
  static constexpr auto MAX_SIZE = std::numeric_limits<std::size_t>::max();
  static_assert(Order > 0 && Order <= MAX_SIZE - 2 && Order + 1 <= MAX_SIZE / (Order + 2));
  static_assert(Corners == 3 || Corners == 4);
  static constexpr std::size_t COUNT =
      Corners == 3 ? (Order + 1) * (Order + 2) / 2 : (Order + 1) * (Order + 1);

 public:
  template <std::integral... Ids>
    requires(sizeof...(Ids) == COUNT)
  constexpr LagrangeCell(Ids... ids) : m_nodes{static_cast<std::size_t>(ids)...} {}

  operator CellInput() const;

 private:
  std::array<std::size_t, COUNT> m_nodes;
  friend class CellInput;
};

/// List nodes with local x varying fastest. For order two use [v0, m01, v1, m20, m12, v2].
template <std::size_t Order>
using Triangle = LagrangeCell<Order, 3>;
/// List nodes with local x varying fastest. For order one use [v0, v1, v3, v2] in terms of
/// perimeter vertices.
template <std::size_t Order>
using Quadrilateral = LagrangeCell<Order, 4>;

/// A triangle or quadrilateral with complete reference lattice connectivity.
class CellInput {
 public:
  template <std::size_t Order, std::size_t Corners>
  explicit CellInput(const LagrangeCell<Order, Corners>& cell)
      : m_kind(Corners == 3 ? CellKind::Triangle : CellKind::Quadrilateral),
        m_order(Order),
        m_nodes(cell.m_nodes.begin(), cell.m_nodes.end()) {}

 private:
  CellKind m_kind;
  std::size_t m_order;
  std::vector<std::size_t> m_nodes;
  friend class Mesh;
};

template <std::size_t Order, std::size_t Corners>
LagrangeCell<Order, Corners>::operator CellInput() const {
  return CellInput{*this};
}

/// Cell connectivity, physical coordinates and named regions.
class Mesh {
 public:
  Mesh() = default;
  /** @brief Own the mesh data and check any higher-order node rows against the topology. */
  Mesh(Topology topology, Geometry geometry);
  /// Build a 2D mesh from complete triangle and quadrilateral lattices in reference order.
  Mesh(std::initializer_list<CellInput> cells, const std::vector<std::array<double, 2>>& points);

  /// Access the mesh connectivity.
  Topology& topology();
  /// View the mesh connectivity.
  const Topology& topology() const;
  /// Access the mesh coordinates.
  Geometry& geometry();
  /// View the mesh coordinates.
  const Geometry& geometry() const;

  /** @brief Infer and validate a cell's geometry interpolation order. */
  unsigned geometry_order(std::size_t cell_index) const;

  /// Merge top-dimensional cell indices into a named region, assigning a tag on first use.
  void add_region(std::string name, std::vector<std::size_t> cells);
  /// Look up a region by name.
  const Region& region(const std::string& name) const;

 private:
  Topology m_topology;
  Geometry m_geometry;
  std::map<std::string, Region> m_regions;
};

}  // namespace oiseau::mesh
