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

#include "oiseau/mesh/cell.hpp"

namespace oiseau::mesh {

/// Cell types, vertex connectivity and face adjacency.
class Topology {
 public:
  Topology();
  /// Pair vertex lists with cell types.
  Topology(std::vector<std::vector<std::size_t>>&& conn, std::vector<CellType>&& cell_types);
  /// Build cell types from shape identifiers.
  Topology(std::vector<std::vector<std::size_t>>&& conn,
           std::initializer_list<CellKind> cell_kinds);
  /// Take ownership of connectivity and adjacency.
  Topology(Topology&&) = default;
  /// Copy connectivity and adjacency.
  Topology(const Topology&) = default;
  /// Transfer topology storage.
  Topology& operator=(Topology&&) = default;
  /// Replace the topology with a copy.
  Topology& operator=(const Topology&) = default;
  ~Topology();
  /// Access the type of each cell.
  std::span<CellType> cell_types();
  /// View the type of each cell.
  std::span<const CellType> cell_types() const;
  /// Access vertex indices by cell.
  std::span<std::vector<std::size_t>> conn();
  /// View vertex indices by cell.
  std::span<const std::vector<std::size_t>> conn() const;
  /// Access neighboring cells by local face.
  std::span<std::vector<std::size_t>> e_to_e();
  /// View neighboring cells by local face.
  std::span<const std::vector<std::size_t>> e_to_e() const;
  /// Access matching face indices on neighboring cells.
  std::span<std::vector<std::size_t>> e_to_f();
  /// View matching face indices on neighboring cells.
  std::span<const std::vector<std::size_t>> e_to_f() const;
  /// Number of mesh cells.
  std::size_t n_cells() const;
  /// Topological dimension of the mesh.
  int dimension() const;
  /** @brief Refresh derived face adjacency, preserving the previous tables on failure.
   * @details Rebuild after editing cells. A successful rebuild invalidates adjacency views.
   */
  void calculate_connectivity() const;

 private:
  std::vector<std::vector<std::size_t>> m_conn;
  std::vector<std::vector<std::size_t>> m_e_to_v;
  mutable std::vector<std::vector<std::size_t>> m_e_to_e;
  mutable std::vector<std::vector<std::size_t>> m_e_to_f;
  std::vector<CellType> m_cell_types;
  mutable int m_dimension = -1;
};

}  // namespace oiseau::mesh
