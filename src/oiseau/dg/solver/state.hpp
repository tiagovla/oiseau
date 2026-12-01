// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <ranges>
#include <utility>
#include <vector>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

namespace oiseau::dg::solver {

/// Nodal values for an equation system, grouped by Space element group.
///
/// Each array has shape [group cells, group nodes, number of fields]. The
/// component order matches `EquationSystem::fields()`. Arrays use contiguous
/// row-major storage so the solver can evaluate cell-local operators directly.
struct State {
  /// A cell's indices in Space and its read-only [nodes, fields] array view.
  struct CellView {
    using Values = decltype(xt::view(std::declval<const xt::xarray<double>&>(), std::size_t{0},
                                     xt::all(), xt::all()));

    std::size_t group_index{};
    std::size_t group_cell_index{};
    Values values;
  };

  std::vector<xt::xarray<double>> groups;

  /// Visits each group's cells in row order. The state and its arrays must outlive the views.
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

/// Updates target = target_scale * target + source_scale * source.
/// Target and source may be the same state.
inline void scale_add_in_place(State& target, double target_scale, const State& source,
                               double source_scale) {
  for (std::size_t group = 0; group < target.groups.size(); ++group) {
    auto* values = target.groups[group].data();
    const auto* source_values = source.groups[group].data();
    for (std::size_t index = 0; index < target.groups[group].size(); ++index) {
      const auto old_value = values[index];
      const auto added_value = source_values[index];
      values[index] = target_scale * old_value + source_scale * added_value;
    }
  }
}

inline State add_scaled(const State& base, const State& increment, double scale) {
  auto result = base;
  for (std::size_t group = 0; group < result.groups.size(); ++group) {
    auto* values = result.groups[group].data();
    const auto* differences = increment.groups[group].data();
    for (std::size_t index = 0; index < result.groups[group].size(); ++index) {
      values[index] += scale * differences[index];
    }
  }
  return result;
}

}  // namespace oiseau::dg::solver
