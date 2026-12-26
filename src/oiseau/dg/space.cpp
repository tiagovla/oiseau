// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/space.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/dg/geometry/cell_mapping.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/utils/logging.hpp"

namespace oiseau::dg {
namespace {

using GroupKey = std::pair<mesh::CellKind, unsigned>;

struct ActiveCell {
  std::size_t mesh_index = 0;
  mesh::CellType type = nullptr;
  unsigned order = 0;
};

std::vector<unsigned> uniform_orders(const mesh::Mesh& mesh, unsigned order) {
  const auto cell_types = mesh.topology().cell_types();
  const auto dimension = mesh.topology().dimension();
  const auto cell_count = static_cast<std::size_t>(std::ranges::count_if(
      cell_types, [dimension](const auto* cell) { return cell->dimension() == dimension; }));
  return std::vector<unsigned>(cell_count, order);
}

std::vector<ActiveCell> active_cells(std::span<const mesh::CellType> cell_types,
                                     const std::vector<unsigned>& orders, int dimension) {
  const auto count = static_cast<std::size_t>(std::ranges::count_if(
      cell_types, [dimension](const auto* cell) { return cell->dimension() == dimension; }));
  if (orders.size() != count) {
    throw std::invalid_argument(
        "A polynomial order must be provided for every top-dimensional cell");
  }

  std::vector<ActiveCell> cells;
  cells.reserve(count);
  std::size_t order_index = 0;
  for (std::size_t mesh_index = 0; mesh_index < cell_types.size(); ++mesh_index) {
    const auto* type = cell_types[mesh_index];
    if (type->dimension() != dimension) continue;

    const auto order = orders[order_index++];
    if (order == 0) throw std::invalid_argument("Polynomial orders must be greater than zero");
    cells.push_back({.mesh_index = mesh_index, .type = type, .order = order});
  }
  return cells;
}

}  // namespace

Space::Space(const mesh::Mesh& mesh, const std::vector<unsigned>& orders)
    : m_geometry(mesh), m_orders(orders) {
  const auto& topology = mesh.topology();
  const auto& mesh_geometry = mesh.geometry();
  const auto dimension = topology.dimension();
  const auto cells = active_cells(topology.cell_types(), orders, dimension);

  std::map<GroupKey, std::size_t> group_sizes;
  for (const auto& cell : cells) ++group_sizes[{cell.type->kind(), cell.order}];
  LOG_DEBUG("Building {}D DG space for {} cells in {} groups", dimension, cells.size(),
            group_sizes.size());

  std::map<GroupKey, std::size_t> group_indices;
  for (const auto& [key, count] : group_sizes) {
    const auto node_count =
        nodal::get_ref_element(detail::ref_type_for(key.first), key.second)->number_of_nodes();
    ElementGroup group{
        .kind = key.first,
        .order = key.second,
        .cell_indices = {},
        .nodes = xt::xarray<double>::from_shape({count, node_count, mesh_geometry.dim()}),
    };
    group.cell_indices.reserve(count);
    group_indices.emplace(key, m_element_groups.size());
    m_element_groups.emplace_back(std::move(group));
  }

  for (const auto& cell : cells) {
    const auto kind = cell.type->kind();
    auto& group = m_element_groups[group_indices.at({kind, cell.order})];
    const auto row = group.cell_indices.size();
    const auto& mapping = m_geometry.cell(cell.mesh_index);
    const auto element = nodal::get_ref_element(detail::ref_type_for(kind), cell.order);
    for (std::size_t n = 0; n < element->number_of_nodes(); ++n) {
      std::array<double, 3> reference{};
      std::copy_n(element->r().data() + n * mapping.dimension(), mapping.dimension(),
                  reference.begin());
      const auto point = mapping.evaluate(reference).point;
      for (std::size_t d = 0; d < mesh_geometry.dim(); ++d) {
        group.nodes(row, n, d) = d < mapping.dimension() ? point[d] : 0.0;
      }
    }
    group.cell_indices.push_back(cell.mesh_index);
  }
}

Space::Space(const mesh::Mesh& mesh, unsigned order) : Space(mesh, uniform_orders(mesh, order)) {}

std::span<const Space::ElementGroup> Space::element_groups() const { return {m_element_groups}; }

const Space::ElementGroup* Space::element_group(mesh::CellKind kind, unsigned order) const {
  const auto group = std::ranges::find_if(m_element_groups, [kind, order](const auto& candidate) {
    return candidate.kind == kind && candidate.order == order;
  });
  return group == m_element_groups.end() ? nullptr : &*group;
}

std::span<const unsigned> Space::orders() const { return {m_orders}; }

}  // namespace oiseau::dg
