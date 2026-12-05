// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <span>

#include "oiseau/dg/solver/linear_dg.hpp"

namespace pec_cavity {

using oiseau::dg::solver::LinearDG1D;
using oiseau::dg::solver::LinearDG2D;
using oiseau::dg::solver::LinearDG3D;

inline void pec_wall_1d(std::span<const double>, const LinearDG1D::Normal&,
                        std::span<double> exterior_trace) {
  // Reflect the tangential electric field at both PEC endpoints.
  exterior_trace[0] *= -1.0;
}

inline void pec_wall_tm(std::span<const double>, const LinearDG2D::Normal&,
                        std::span<double> exterior_trace) {
  exterior_trace[0] *= -1.0;
}

inline void tm_upwind_flux(std::span<const double> interior_trace,
                           std::span<const double> exterior_trace, const LinearDG2D::Normal& normal,
                           std::span<const double> interior_normal_flux,
                           std::span<const double> exterior_normal_flux, std::span<double> flux) {
  const auto [nx, ny] = normal;
  const double jump_ez = exterior_trace[0] - interior_trace[0];
  const double jump_ht =
      ny * (exterior_trace[1] - interior_trace[1]) - nx * (exterior_trace[2] - interior_trace[2]);
  flux[0] = 0.5 * (interior_normal_flux[0] + exterior_normal_flux[0] - jump_ez);
  flux[1] = 0.5 * (interior_normal_flux[1] + exterior_normal_flux[1] - ny * jump_ht);
  flux[2] = 0.5 * (interior_normal_flux[2] + exterior_normal_flux[2] + nx * jump_ht);
}

inline void pec_wall_3d(std::span<const double> interior_trace, const LinearDG3D::Normal& normal,
                        std::span<double> exterior_trace) {
  // Keep the normal electric component and reflect the tangential components.
  const double normal_e =
      interior_trace[0] * normal[0] + interior_trace[1] * normal[1] + interior_trace[2] * normal[2];
  for (std::size_t physical_axis = 0; physical_axis < normal.size(); ++physical_axis) {
    exterior_trace[physical_axis] =
        2.0 * normal_e * normal[physical_axis] - interior_trace[physical_axis];
  }
}

}  // namespace pec_cavity
