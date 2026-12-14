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

inline void tm_upwind_flux(const LinearDG2D::FaceSample& face, std::span<double> flux) {
  enum Component : std::size_t { Ez, Hx, Hy };
  const auto [nx, ny] = face.normal();
  const double jump_ht = ny * face.jump(Hx) - nx * face.jump(Hy);

  flux[Ez] = face.average_flux(Ez) - 0.5 * face.jump(Ez);
  flux[Hx] = face.average_flux(Hx) - 0.5 * ny * jump_ht;
  flux[Hy] = face.average_flux(Hy) + 0.5 * nx * jump_ht;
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
