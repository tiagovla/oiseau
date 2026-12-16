// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace wave_propagation {

using oiseau::dg::Integration;

enum Component : std::size_t { Ey, Hz };

/// Integrate (epsilon E^2 + mu H^2) / 2 using the common mass matrix of the uniform cells.
/// Both media have unit permeability.
inline double cell_energy(const oiseau::dg::solver::State& state, std::size_t cell,
                          const Integration::Matrix& mass, double epsilon) {
  const auto& u = state.groups.front();
  double energy = 0.0;
  for (std::size_t i = 0; i < mass.shape()[0]; ++i) {
    for (std::size_t j = 0; j < mass.shape()[1]; ++j) {
      energy += mass(i, j) *
                (epsilon * u(cell, i, Ey) * u(cell, j, Ey) + u(cell, i, Hz) * u(cell, j, Hz));
    }
  }
  return 0.5 * energy;
}

/// Compare the fields and energy fractions with the dielectric interface solution at t = 1.
inline int check_dielectric_solution(const oiseau::dg::Space& space, double (*gaussian)(double),
                                     const oiseau::dg::solver::State& initial,
                                     const oiseau::dg::solver::State& state) {
  const auto mass = Integration(space).cell(0).mass();
  const auto& glass_cells = space.mesh().region("glass").cells();
  const auto& group = space.element_groups().front();
  const auto& u = state.groups.front();
  double incident = 0.0, reflected = 0.0, transmitted = 0.0;
  double minimum = 0.0, maximum = 0.0, error = 0.0;
  for (std::size_t row = 0; row < group.cell_indices.size(); ++row) {
    const bool glass = std::ranges::binary_search(glass_cells, group.cell_indices[row]);
    const double epsilon = glass ? 4.0 : 1.0;
    incident += cell_energy(initial, row, mass, epsilon);
    (glass ? transmitted : reflected) += cell_energy(state, row, mass, epsilon);
    for (std::size_t i = 0; i < u.shape()[1]; ++i) {
      const double x = group.nodes(row, i, 0);
      // At t=1 the reflected pulse is centered at 0.5. In glass the speed and width halve.
      const double e =
          glass ? (2.0 / 3.0) * gaussian(2.0 * (x - 1.25)) : (-1.0 / 3.0) * gaussian(x - 0.5);
      const double h = glass ? 2.0 * e : -e;
      minimum = std::min(minimum, u(row, i, Ey));
      maximum = std::max(maximum, u(row, i, Ey));
      error = std::max({error, std::abs(u(row, i, Ey) - e), std::abs(u(row, i, Hz) - h)});
    }
  }
  reflected /= incident;
  transmitted /= incident;
  std::cout << std::setprecision(10) << "Reflected E peak     " << minimum << " (expected -1/3)\n"
            << "Transmitted E peak   " << maximum << " (expected 2/3)\n"
            << "Reflected energy     " << reflected << " (expected 1/9)\n"
            << "Transmitted energy   " << transmitted << " (expected 8/9)\n"
            << "Maximum field error  " << error << '\n';
  const bool energy_matches =
      std::abs(reflected - 1.0 / 9.0) < 1e-6 && std::abs(transmitted - 8.0 / 9.0) < 1e-6;
  return error < 1e-4 && energy_matches ? 0 : 1;
}

}  // namespace wave_propagation
