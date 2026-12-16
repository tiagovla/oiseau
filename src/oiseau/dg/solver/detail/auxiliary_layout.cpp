// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/detail/auxiliary_layout.hpp"

#include <algorithm>
#include <stdexcept>

namespace oiseau::dg::solver::detail {

AuxiliaryLayout::AuxiliaryLayout(const Problem& problem, const Integration& integration)
    : m_problem(problem),
      m_local(std::ranges::any_of(problem.equations().equations(), [](const Equation& eq) {
        return std::ranges::any_of(eq.terms, [](const LinearTerm& t) {
          return t.derivative == Derivative::Value && t.coefficient != 0.;
        });
      })) {
  const auto models = problem.auxiliary();
  if (!m_local && models.empty()) return;

  // Partition work by active models, keeping one compact state block per explicit model and group.
  m_active.resize(integration.cells().size());
  for (std::size_t id = 0; id < models.size(); ++id) {
    const auto& cells = models[id].region.cells();
    std::map<std::size_t, Indices> groups;
    for (auto index : cells) {
      if (index >= m_active.size() || !integration.cell(index).has_group()) {
        throw std::invalid_argument("ADE cell is outside the DG space");
      }
      m_active[index].push_back(id);
      const auto& cell = integration.cell(index);
      if (!models[id].model.fields.empty()) {
        groups[cell.group_index].push_back(cell.group_cell_index);
      }
    }
    for (auto& [group, rows] : groups) {
      std::ranges::sort(rows);
      m_blocks[{id, group}] = blocks.size();
      blocks.push_back({.assignment = id,
                        .group_index = group,
                        .rows = std::move(rows),
                        .fields = models[id].model.fields});
    }
  }
}

auto AuxiliaryLayout::partition(const Space::ElementGroup& group) const
    -> std::map<Indices, Indices> {
  std::map<Indices, Indices> sets;
  if (m_active.empty()) return sets;
  for (std::size_t r = 0; r < group.cell_indices.size(); ++r) {
    const auto& ids = m_active[group.cell_indices[r]];
    if (m_local || !ids.empty()) sets[ids].push_back(r);
  }
  return sets;
}

LocalRows AuxiliaryLayout::bind(std::size_t group, Indices rows,
                                std::span<const std::size_t> ids) const {
  const auto models = m_problem.auxiliary();
  LocalRows result{.group = group, .slots = {}};
  result.slots.reserve(ids.size() + 1);
  result.slots.push_back(
      {.block = group, .width = m_problem.equations().fields().size(), .rows = std::move(rows)});
  const auto& primary = result.slots.front().rows;
  for (const auto id : ids) {
    auto& slot = result.slots.emplace_back();
    const auto& fields = models[id].model.fields;
    if (fields.empty()) continue;
    slot.width = fields.size();
    slot.rows.reserve(primary.size());
    slot.block = m_blocks.at({id, group});
    const auto& all = blocks[slot.block].rows;
    for (const auto row : primary) {
      slot.rows.push_back(
          static_cast<std::size_t>(std::ranges::lower_bound(all, row) - all.begin()));
    }
  }
  return result;
}
}  // namespace oiseau::dg::solver::detail
