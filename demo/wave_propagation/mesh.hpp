// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace wave_propagation {

/// Build a uniform line on [0, 2] with the glass region on [1, 2].
inline oiseau::mesh::Mesh interface_mesh(std::size_t cells_per_medium) {
  using namespace oiseau::mesh;
  const auto count = 2 * cells_per_medium;
  std::vector<double> vertices(count + 1);
  std::vector<std::vector<std::size_t>> cells(count);
  std::vector<std::size_t> glass;
  for (std::size_t i = 0; i < count; ++i) {
    vertices[i] = static_cast<double>(i) / cells_per_medium;
    cells[i] = {i, i + 1};
    if (i >= cells_per_medium) glass.push_back(i);
  }
  vertices.back() = 2.0;
  const auto interval = get_cell_type(CellKind::Interval);
  Mesh mesh{Topology(std::move(cells), std::vector<CellType>(count, interval)),
            oiseau::mesh::Geometry(std::move(vertices), 1)};
  mesh.add_region("glass", std::move(glass));
  return mesh;
}

}  // namespace wave_propagation
