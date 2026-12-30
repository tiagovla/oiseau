// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <utility>
#include <vector>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/containers/xtensor.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/field.hpp"

namespace oiseau::dg::solver {

/** @brief Map one region's auxiliary state to a single Space element group. */
struct AuxiliaryBlock {
  std::size_t assignment{};       ///< Index in Problem::auxiliary().
  std::size_t group_index{};      ///< Index into Space::element_groups().
  std::vector<std::size_t> rows;  ///< Primary group row for each active auxiliary row.
  std::vector<Field> fields;      ///< Auxiliary components in declaration order.
};

/// Nodal values for an equation system, grouped by Space element group.
///
/// Each array has shape [group cells, group nodes, number of fields]. The
/// component order matches `EquationSystem::fields()`. Arrays use contiguous
/// row-major storage so the solver can evaluate cell-local operators directly.
struct State {
  /// A cell's indices in Space and its read-only [nodes, fields] array view.
  struct CellView {
    /// Read-only view indexed by node and field.
    using Values = decltype(xt::view(std::declval<const xt::xarray<double>&>(), std::size_t{0},
                                     xt::all(), xt::all()));

    std::size_t group_index{};       ///< Element group containing the cell.
    std::size_t group_cell_index{};  ///< Cell row within the group.
    Values values;                   ///< Field values at each cell node.
  };

  /// Primary values indexed by group, then cell, node and field.
  std::vector<xt::xarray<double>> groups;
  /// [active cells, nodes, local fields] in LinearDG::auxiliary_blocks() order.
  std::vector<xt::xtensor<double, 3>> auxiliary{};

  /// Visits each primary group's cells in row order. The state and its arrays must outlive the
  /// views.
  auto cells() const& {
    return std::views::iota(std::size_t{0}, groups.size()) |
           std::views::transform([this](std::size_t group_index) {
             const auto& group = groups[group_index];
             return std::views::iota(std::size_t{0}, group.shape()[0]) |
                    std::views::transform([&group, group_index](std::size_t row) {
                      return CellView{.group_index = group_index,
                                      .group_cell_index = row,
                                      .values = xt::view(group, row, xt::all(), xt::all())};
                    });
           }) |
           std::views::join;
  }

  auto cells() const&& = delete;
};

namespace detail {
// Arithmetic also accepts lower-rank arrays used by standalone time integrators.
inline void validate_storage(const auto& values) {
  const auto& shape = values.shape();
  const auto& strides = values.strides();
  if (strides.size() != shape.size()) throw std::invalid_argument("Invalid state strides");
  std::size_t size = 1;
  for (std::size_t axis = shape.size(); axis > 0; --axis) {
    const auto extent = shape[axis - 1];
    if (extent > 1 && std::cmp_not_equal(strides[axis - 1], size)) {
      throw std::invalid_argument("State arrays must use contiguous row-major storage");
    }
    if (extent && size > std::numeric_limits<std::size_t>::max() / extent) {
      throw std::invalid_argument("State shape overflows storage size");
    }
    size *= extent;
  }
  if (size != values.storage().size()) throw std::invalid_argument("Invalid state storage size");
}

inline void validate_compatible(const auto& a, const auto& b) {
  if (a.size() != b.size()) throw std::invalid_argument("State group counts differ");
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].shape() != b[i].shape()) {
      throw std::invalid_argument("State group shapes differ");
    }
    validate_storage(a[i]);
    if (&a != &b) validate_storage(b[i]);
  }
}
}  // namespace detail

/// Throws std::invalid_argument before writing if group shapes or storage are incompatible.
/// Updates target = target_scale * target + source_scale * source.
/// Target and source may be the same state.
inline void scale_add_in_place(State& target, double target_scale, const State& source,
                               double source_scale) {
  detail::validate_compatible(target.groups, source.groups);
  detail::validate_compatible(target.auxiliary, source.auxiliary);
  const auto update = [&](auto& out, const auto& in) {
    for (std::size_t group = 0; group < out.size(); ++group) {
      auto* values = out[group].data();
      const auto* source_values = in[group].data();
      for (std::size_t index = 0; index < out[group].size(); ++index) {
        values[index] = target_scale * values[index] + source_scale * source_values[index];
      }
    }
  };
  update(target.groups, source.groups);
  update(target.auxiliary, source.auxiliary);
}

inline State add_scaled(const State& base, const State& increment, double scale) {
  auto result = base;
  scale_add_in_place(result, 1.0, increment, scale);
  return result;
}

}  // namespace oiseau::dg::solver
