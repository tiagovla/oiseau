// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <ranges>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/solver/state.hpp"

namespace pec_cavity {

inline int report_half_period_error(const oiseau::dg::EquationSystem& equations,
                                    const oiseau::dg::Field& ez,
                                    const oiseau::dg::solver::State& final_state,
                                    const oiseau::dg::solver::State& initial_state) {
  // The exact electric field changes sign after half a period.
  const auto field = equations.field_index(ez);
  double max_error = 0.0;
  for (const auto& [cell, start] : std::views::zip(final_state.cells(), initial_state.cells())) {
    for (std::size_t node = 0; node < cell.values.shape()[0]; ++node) {
      const auto error = std::abs(cell.values(node, field) + start.values(node, field));
      if (!std::isfinite(error)) {
        std::cerr << "Nonfinite electric field\n";
        return 1;
      }
      max_error = std::max(max_error, error);
    }
  }
  std::cout << "Maximum Ez error after half a period: " << max_error << '\n';
  return max_error < 0.03 ? 0 : 1;
}

}  // namespace pec_cavity
