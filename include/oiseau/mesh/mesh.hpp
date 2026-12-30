// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/region.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau::mesh {
/// Cell connectivity, physical coordinates and named regions.
class Mesh {
 public:
  Mesh() = default;
  /** @brief Own the mesh data and check any higher-order node rows against the topology. */
  Mesh(Topology topology, Geometry geometry);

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
