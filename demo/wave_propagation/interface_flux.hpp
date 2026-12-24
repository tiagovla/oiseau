// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cmath>
#include <cstddef>
#include <span>

#include "oiseau/dg/material.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"

namespace wave_propagation {

/// Match tangential fields using the impedances on both sides of each face.
inline oiseau::dg::solver::LinearDG1D::NumericalFlux interface_flux(oiseau::dg::Parameter eps,
                                                                    oiseau::dg::Parameter mu) {
  using Solver = oiseau::dg::solver::LinearDG1D;
  return [eps, mu](const Solver::FaceSample& face, std::span<double> flux) {
    constexpr std::size_t Ey = 0, Hz = 1;
    const auto& inside = face.interior_material();
    const auto& outside = face.exterior_material();
    const double z_in = std::sqrt(inside[mu] / inside[eps]);
    const double z_out = std::sqrt(outside[mu] / outside[eps]);
    flux[Ey] = (z_in * face.interior_flux(Ey) + z_out * face.exterior_flux(Ey) - face.jump(Ey)) /
               (z_in + z_out);
    flux[Hz] = (z_out * face.interior_flux(Hz) + z_in * face.exterior_flux(Hz) -
                z_in * z_out * face.jump(Hz)) /
               (z_in + z_out);
  };
}

}  // namespace wave_propagation
