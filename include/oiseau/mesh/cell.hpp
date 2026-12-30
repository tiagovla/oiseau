// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace oiseau::mesh {

class Cell;
using CellType = const Cell*;

enum class CellKind {
  Undefined = 0,
  Point,
  Interval,
  Triangle,
  Quadrilateral,
  Tetrahedron,
  Hexahedron
};

CellType get_cell_type(const CellKind cell);

/// Reference cell geometry and entity connectivity.
class Cell {
 protected:
  CellKind m_kind = CellKind::Undefined;  ///< Shape identifier.
  std::string m_name;                     ///< Cell type name.
  int m_dim{};                            ///< Topological dimension.
  /// Incidence lists by dimension and local entity index.
  std::vector<std::vector<std::vector<std::vector<int>>>> m_topology;
  /// Reference coordinates and array shape.
  std::pair<std::vector<double>, std::array<std::size_t, 2>> m_geometry;
  CellType m_facet = nullptr;  ///< Type of a codimension-one entity.
  CellType m_edge = nullptr;   ///< Type of a one-dimensional entity.

 public:
  virtual ~Cell() = default;
  /// Return the facet type.
  virtual CellType facet() { return m_facet; };
  /// Return the edge type.
  virtual CellType edge() { return m_edge; };
  /// Return the cell type name.
  std::string_view name() const;
  /// Return the topological dimension.
  int dimension() const;
  /// Count entities of the given dimension.
  int num_entities(int dim) const;
  /// List vertex indices for each entity of the given dimension.
  std::vector<std::vector<int>> get_entity_vertices(int dim) const;
  /// Return incidence lists for entity `dim1` of dimension `dim0`.
  std::vector<std::vector<int>> get_sub_entities(int dim0, int dim1) const;
  /// Return the full incidence table.
  const std::vector<std::vector<std::vector<std::vector<int>>>>& topology() const {
    return m_topology;
  }
  /// Count entities, returning zero above the cell dimension.
  int num_sub_entities(int dim) const;
  /// Return the shape identifier.
  CellKind kind() const { return m_kind; }
};

/// Zero-dimensional reference point.
class PointCell : public Cell {
 public:
  PointCell();
};

/// Reference line segment.
class IntervalCell : public Cell {
 public:
  IntervalCell();
};

/// Reference triangle.
class TriangleCell : public Cell {
 private:
 public:
  TriangleCell();
};

/// Reference quadrilateral.
class QuadrilateralCell : public Cell {
 public:
  QuadrilateralCell();
};

/// Reference tetrahedron.
class TetrahedronCell : public Cell {
 public:
  TetrahedronCell();
};

/// Reference hexahedron.
class HexahedronCell : public Cell {
 public:
  HexahedronCell();
};

}  // namespace oiseau::mesh
