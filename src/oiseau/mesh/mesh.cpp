// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/mesh/mesh.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/region.hpp"
#include "oiseau/mesh/topology.hpp"

using namespace oiseau::mesh;

namespace {

unsigned infer_geometry_order(std::span<const std::size_t> nodes, CellType cell_type,
                              std::span<const std::size_t> corners) {
  if (nodes.empty()) return 1;
  const auto dim = cell_type->dimension();
  const auto kind = cell_type->kind();
  const bool simplex = kind == CellKind::Triangle || kind == CellKind::Tetrahedron;
  if (dim < 1 || dim > 3) {
    throw std::invalid_argument("Geometry nodes require a supported cell type");
  }

  // A nonempty row holds a complete high-order lattice. Empty rows use the corners.
  std::size_t order = 1;
  std::size_t count = 0;
  do {
    if (order >= std::numeric_limits<std::size_t>::max() - static_cast<std::size_t>(dim)) {
      throw std::invalid_argument("Invalid geometry node count");
    }
    ++order;
    count = order + 1;
    for (std::size_t d = 2; std::cmp_less_equal(d, dim); ++d) {
      const auto factor = simplex ? order + d : order + 1;
      if (count > std::numeric_limits<std::size_t>::max() / factor) {
        throw std::invalid_argument("Invalid geometry node count");
      }
      count = simplex ? count * factor / d : count * factor;
    }
  } while (count < nodes.size());
  if (nodes.size() != count || !std::in_range<unsigned>(order)) {
    throw std::invalid_argument("Invalid geometry node count");
  }

  const auto n = order + 1;
  std::vector<std::size_t> expected{nodes[0], nodes[order]};
  if (simplex) {
    expected.push_back(nodes[n * (n + 1) / 2 - 1]);
    if (dim == 3) expected.push_back(nodes.back());
  } else if (dim >= 2) {
    expected.insert(expected.end(), {nodes[n * n - 1], nodes[n * order]});
    if (dim == 3) {
      const auto top = n * n * order;
      expected.insert(expected.end(),
                      {nodes[top], nodes[top + order], nodes.back(), nodes[top + n * order]});
    }
  }
  if (!std::ranges::equal(expected, corners)) {
    throw std::invalid_argument("Geometry nodes disagree with topology corners");
  }
  return static_cast<unsigned>(order);
}

}  // namespace

Mesh::Mesh(Topology topology, Geometry geometry)
    : m_topology(std::move(topology)), m_geometry(std::move(geometry)) {
  for (std::size_t i = 0; i < m_geometry.cell_nodes().size(); ++i) (void)geometry_order(i);
}

Topology& Mesh::topology() { return m_topology; }
const Topology& Mesh::topology() const { return m_topology; }
Geometry& Mesh::geometry() { return m_geometry; }
const Geometry& Mesh::geometry() const { return m_geometry; }

unsigned Mesh::geometry_order(std::size_t cell_index) const {
  const auto cell_types = m_topology.cell_types();
  const auto nodes = m_geometry.cell_nodes();
  if (cell_types.size() != m_topology.n_cells()) {
    throw std::invalid_argument("Mesh cell types and connectivity counts must match");
  }
  if (!nodes.empty() && nodes.size() != cell_types.size()) {
    throw std::invalid_argument("Geometry element count must match topology");
  }
  if (cell_index >= cell_types.size()) throw std::out_of_range("Mesh cell index is out of range");
  const auto* cell_type = cell_types[cell_index];
  if (!cell_type) throw std::invalid_argument("Mesh cell type cannot be null");
  if (nodes.empty()) return 1;
  return infer_geometry_order(nodes[cell_index], cell_type, m_topology.conn()[cell_index]);
}

void Mesh::add_region(std::string name, std::vector<std::size_t> cells) {
  if (name.empty()) throw std::invalid_argument("Region name cannot be empty");
  const auto cell_types = std::as_const(m_topology).cell_types();
  if (cell_types.size() != m_topology.n_cells()) {
    throw std::invalid_argument("Cell connectivity and cell type counts must match");
  }
  const auto dimension = m_topology.dimension();
  for (const auto index : cells) {
    if (index >= cell_types.size()) {
      throw std::out_of_range("Region cell index is outside the mesh");
    }
    if (cell_types[index]->dimension() != dimension) {
      throw std::invalid_argument("Region cells must have the mesh dimension");
    }
  }

  if (const auto region_it = m_regions.find(name); region_it != m_regions.end()) {
    region_it->second.add_cells(std::move(cells));
  } else {
    m_regions.try_emplace(name, m_regions.size() + 1, name, std::move(cells));
  }
}

const Region& Mesh::region(const std::string& name) const { return m_regions.at(name); }
