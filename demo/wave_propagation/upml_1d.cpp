// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

/**
 * @file
 * @brief Compare a bare conducting wall with a UPML inside Lorentz glass.
 * @details Both runs use the same glass, incident pulse and conducting endpoints.
 * The layer covers the last quarter of the domain. Sample the returning wave
 * at x=1.25 before the left wall reflection reaches the probe.
 *
 * @verbatim
 * PEC                                                           PEC
 * +-------------------------------+-------------------------------+
 * |             vacuum            |         Lorentz glass         |
 * |                               |     probe     |     UPML      |
 * +-------------------------------+-------+-------+---------------+
 * 0                               1     1.25     1.5              2   x
 * @endverbatim
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <utility>
#include <vector>

#include "mesh.hpp"
#include "oiseau.hpp"

namespace {
using namespace oiseau::dg;
using Solver = solver::LinearDG1D;

constexpr std::size_t cells_per_medium = 80;
constexpr double layer_start = 1.5;
constexpr double probe_x = 1.25;

/// Measure the peak returning electric field at the probe during 2.1 < t <= 2.6.
double reflected_peak(const Space& space, const Problem& problem, const Field& ey,
                      const Field& hz) {
  const Solver simulation(
      space, problem,
      {.flux = Solver::rusanov([](const auto&) { return 1.; }),
       .boundary_state = [](auto, auto, auto exterior) { exterior[0] *= -1.; }});
  const auto pulse = [](double x) { return std::exp(-200. * (x - 0.5) * (x - 0.5)); };
  auto state = simulation.initial_state(ey, pulse);
  simulation.set_initial_condition(state, hz, pulse);

  // The probe lies on the left node of a cell in this uniform mesh.
  constexpr auto probe_cell = static_cast<std::size_t>(probe_x * cells_per_medium);
  constexpr double dt = 0.0005;
  constexpr std::size_t steps_per_sample = 20;
  constexpr std::size_t first_sample = 211;
  constexpr std::size_t last_sample = 260;
  oiseau::time::LSRK54 integrator;
  double peak = 0.;
  for (std::size_t sample = 1; sample <= last_sample; ++sample) {
    const double start = (sample - 1) * steps_per_sample * dt;
    oiseau::time::run(integrator, simulation, state, start, dt, steps_per_sample);
    if (sample >= first_sample) {
      peak = std::max(peak, std::abs(state.groups.front()(probe_cell, 0, 0)));
    }
  }
  return peak;
}
}  // namespace

int main() {
  auto mesh = wave_propagation::interface_mesh(cells_per_medium);
  constexpr auto first_layer_cell = static_cast<std::size_t>(layer_start * cells_per_medium);
  std::vector<std::size_t> layer_cells;
  for (auto cell = first_layer_cell; cell < mesh.topology().n_cells(); ++cell) {
    layer_cells.push_back(cell);
  }
  mesh.add_region("layer", std::move(layer_cells));
  const Space space(mesh, 3);
  const auto& glass = mesh.region("glass");
  const auto& layer = mesh.region("layer");

  const Field ey{"Ey"}, hz{"Hz"};
  const EquationSystem maxwell({ey, hz}, {dt(ey) == -dx(hz), dt(hz) == -dx(ey)});
  Problem problem(maxwell);
  const auto pole =
      physics::lorentz(ey, {.omega0 = 100., .delta = 0., .delta_epsilon = 0.25, .epsilon0 = 1.});
  problem.add(glass, pole);
  const double bare = reflected_peak(space, problem, ey, hz);

  // The layer damps the instantaneous field. The overlap adds the glass polarization.
  const auto pml = physics::upml_1d(maxwell, {.electric = ey,
                                              .magnetic = hz,
                                              .lower = {0.},
                                              .upper = {layer_start},
                                              .thickness = 2. - layer_start,
                                              .sigma_max = 32.});
  problem.add(layer, pml);
  problem.add(glass & layer, physics::couple(pole, pml));
  std::cout << problem.describe() << '\n';
  const double damped = reflected_peak(space, problem, ey, hz);

  std::cout << "Bare peak   " << bare << "\nUPML peak   " << damped << "\n";
  return bare > 0. && damped < bare ? 0 : 1;
}
