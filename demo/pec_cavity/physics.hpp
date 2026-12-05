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
                        std::span<double> exterior) {
  // Reflect the tangential electric field at both PEC endpoints.
  exterior[0] *= -1.0;
}

inline void pec_wall_tm(std::span<const double>, const LinearDG2D::Normal&,
                        std::span<double> exterior) {
  exterior[0] *= -1.0;
}

inline void tm_upwind_flux(std::span<const double> interior, std::span<const double> exterior,
                           const LinearDG2D::Normal& normal, std::span<const double> f_minus,
                           std::span<const double> f_plus, std::span<double> flux) {
  const auto [nx, ny] = normal;
  const double jump_ez = exterior[0] - interior[0];
  const double jump_ht = ny * (exterior[1] - interior[1]) - nx * (exterior[2] - interior[2]);
  flux[0] = 0.5 * (f_minus[0] + f_plus[0] - jump_ez);
  flux[1] = 0.5 * (f_minus[1] + f_plus[1] - ny * jump_ht);
  flux[2] = 0.5 * (f_minus[2] + f_plus[2] + nx * jump_ht);
}

inline void pec_wall_3d(std::span<const double> interior, const LinearDG3D::Normal& normal,
                        std::span<double> exterior) {
  // Keep the normal electric component and reflect the tangential components.
  const double normal_e =
      interior[0] * normal[0] + interior[1] * normal[1] + interior[2] * normal[2];
  for (std::size_t physical_axis = 0; physical_axis < normal.size(); ++physical_axis) {
    exterior[physical_axis] = 2.0 * normal_e * normal[physical_axis] - interior[physical_axis];
  }
}

}  // namespace pec_cavity
