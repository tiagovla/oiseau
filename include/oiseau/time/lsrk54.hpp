// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "oiseau/time/detail/rhs.hpp"
#include "oiseau/time/integrator.hpp"

namespace oiseau::time {

/// Five-stage, fourth-order low-storage Runge-Kutta scheme
class LSRK54 {
 public:
  /// Advance the state by one low-storage Runge-Kutta step.
  template <typename System, ScaleAddInPlaceState State>
  static void step(System& system, State& state, double time, double time_step) {
    if (!std::isfinite(time)) {
      throw std::invalid_argument("Time must be finite");
    }
    if (!std::isfinite(time_step) || time_step <= 0.0) {
      throw std::invalid_argument("Time step must be finite and positive");
    }

    auto residual = detail::evaluate_rhs(system, time, state);
    scale_add_in_place(residual, 0.0, residual, time_step);
    scale_add_in_place(state, 1.0, residual, B[0]);

    for (std::size_t stage = 1; stage < A.size(); ++stage) {
      const auto derivative = detail::evaluate_rhs(system, time + C[stage] * time_step, state);
      scale_add_in_place(residual, A[stage], derivative, time_step);
      scale_add_in_place(state, 1.0, residual, B[stage]);
    }
  }

 private:
  // The A, B, and C coefficients match nodaldg.utils.integration.rk45.
  static constexpr std::array<double, 5> A = {
      0.0,
      -567301805773.0 / 1357537059087.0,
      -2404267990393.0 / 2016746695238.0,
      -3550918686646.0 / 2091501179385.0,
      -1275806237668.0 / 842570457699.0,
  };
  static constexpr std::array<double, 5> B = {
      1432997174477.0 / 9575080441755.0,  5161836677717.0 / 13612068292357.0,
      1720146321549.0 / 2090206949498.0,  3134564353537.0 / 4481467310338.0,
      2277821191437.0 / 14882151754819.0,
  };
  static constexpr std::array<double, 5> C = {
      0.0,
      1432997174477.0 / 9575080441755.0,
      2526269341429.0 / 6820363962896.0,
      2006345519317.0 / 3224310063776.0,
      2802321613138.0 / 2924317926251.0,
  };
};

}  // namespace oiseau::time
