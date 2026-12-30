// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/utils/logging.hpp"

namespace oiseau::dg::solver::detail {

/// Borrowed field values for one cell.
struct NodalValues {
  const double* data;      ///< First field of the first node.
  std::size_t node_count;  ///< Number of nodes in this cell.
};

/// The space fixes the cell and node axes. The equation system fixes the field order.
template <std::size_t Dimension, typename InitialCondition>
class StateLayout {
 public:
  /// @brief Borrow the primary and regional layouts for validation and initial sampling.
  StateLayout(const Space& space, const EquationSystem& equations,
              std::span<const AuxiliaryBlock> blocks)
      : m_space(space), m_equations(equations), m_blocks(blocks) {}

  /// Check that each group matches the space and stores every field at each node.
  void validate(const State& state) const {
    const auto groups = m_space.element_groups();
    if (state.groups.size() != groups.size()) {
      throw std::invalid_argument("State group count does not match Space");
    }
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
      const auto& values = state.groups[group_index];
      const auto& nodes = groups[group_index].nodes;
      if (values.dimension() != 3 || values.shape()[0] != nodes.shape()[0] ||
          values.shape()[1] != nodes.shape()[1] ||
          values.shape()[2] != m_equations.fields().size()) {
        throw std::invalid_argument(
            "State arrays must have shape [group cells, group nodes, number of fields]");
      }
      validate_storage(values);
    }
    if (state.auxiliary.size() != m_blocks.size()) {
      throw std::invalid_argument("Incorrect ADE block count");
    }
    for (std::size_t i = 0; i < m_blocks.size(); ++i) {
      const auto& values = state.auxiliary[i];
      if (values.shape() != block_shape(m_blocks[i])) {
        throw std::invalid_argument("Incorrect ADE block shape");
      }
      validate_storage(values);
    }
  }

  /// Allocate a zero-filled [cell, node, field] array for each element group.
  State zero_state() const {
    State state;
    const auto fields = m_equations.fields().size();
    const auto groups = m_space.element_groups();
    state.groups.reserve(groups.size());
    for (const auto& group : groups) {
      const auto& shape = group.nodes.shape();
      const std::array<std::size_t, 3> state_shape = {shape[0], shape[1], fields};
      state.groups.emplace_back(xt::zeros<double>(state_shape));
    }
    state.auxiliary.reserve(m_blocks.size());
    for (const auto& block : m_blocks) {
      state.auxiliary.emplace_back(xt::zeros<double>(block_shape(block)));
    }
    return state;
  }

  /// Overwrite one field at every node while preserving the other fields.
  void set_initial_condition(State& state, const Field& field,
                             const InitialCondition& value) const {
    if (!value) throw std::invalid_argument("Initial condition callback cannot be empty");
    validate(state);
    const auto groups = m_space.element_groups();
    bool sampled = false;
    for (std::size_t i = 0; i < m_blocks.size(); ++i) {
      const auto& block = m_blocks[i];
      const auto found =
          std::ranges::find_if(block.fields, [&](const Field& f) { return f.same_as(field); });
      if (found == block.fields.end()) continue;
      sampled = true;
      const auto index = static_cast<std::size_t>(found - block.fields.begin());
      const auto& nodes = groups[block.group_index].nodes;
      for (std::size_t row = 0; row < block.rows.size(); ++row) {
        for (std::size_t node = 0; node < nodes.shape()[1]; ++node) {
          state.auxiliary[i](row, node, index) =
              sample_initial_condition(value, nodes, block.rows[row], node);
        }
      }
    }
    if (sampled) return;
    const auto field_index = m_equations.field_index(field);
    LOG_DEBUG("Sampling initial condition for DG field {} across {} groups", field_index,
              groups.size());
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
      const auto& nodes = groups[group_index].nodes;
      for (std::size_t cell = 0; cell < nodes.shape()[0]; ++cell) {
        for (std::size_t node = 0; node < nodes.shape()[1]; ++node) {
          state.groups[group_index](cell, node, field_index) =
              sample_initial_condition(value, nodes, cell, node);
        }
      }
    }
  }

  /// Initialize the requested field and leave all other fields zero.
  State initial_state(const Field& field, const InitialCondition& value) const {
    auto state = zero_state();
    set_initial_condition(state, field, value);
    return state;
  }

  /// Locate the first field of the first node in this cell without copying the state.
  static NodalValues nodal_values(const State& state, const Integration::CellRule& cell,
                                  std::size_t fields) {
    const auto& group = state.groups[cell.group_index];
    const auto node_count = group.shape()[1];
    return {.data = group.data() + cell.group_cell_index * node_count * fields,
            .node_count = node_count};
  }

  /// Access a cell's writable residual entries.
  static std::span<double> cell_derivative(State& output, const Integration::CellRule& cell,
                                           std::size_t fields) {
    auto& group = output.groups[cell.group_index];
    const auto size = group.shape()[1] * fields;
    return {group.data() + cell.group_cell_index * size, size};
  }

 private:
  std::array<std::size_t, 3> block_shape(const AuxiliaryBlock& block) const {
    return {block.rows.size(), m_space.element_groups()[block.group_index].nodes.shape()[1],
            block.fields.size()};
  }

  // Pass the physical coordinates of one node to the dimension-specific callback.
  static double sample_initial_condition(const InitialCondition& value,
                                         const xt::xarray<double>& nodes, std::size_t cell,
                                         std::size_t node) {
    if constexpr (Dimension == 1) {
      return value(nodes(cell, node, 0));
    } else if constexpr (Dimension == 2) {
      return value(nodes(cell, node, 0), nodes(cell, node, 1));
    } else {
      return value(nodes(cell, node, 0), nodes(cell, node, 1), nodes(cell, node, 2));
    }
  }

  const Space& m_space;
  const EquationSystem& m_equations;
  std::span<const AuxiliaryBlock> m_blocks;
};

}  // namespace oiseau::dg::solver::detail
