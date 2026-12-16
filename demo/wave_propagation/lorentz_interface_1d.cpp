// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

/**
 * @file
 * @brief Scatter a Gaussian pulse at a vacuum to lossless Lorentz interface.
 * @details The right half of [0,2] contains a single electric pole. Both media have
 * unit instantaneous permittivity and permeability. Check the total field and
 * oscillator energy before the scattered waves reach the outer boundaries.
 *
 * @verbatim
 * +-------------------------------+-------------------------------+
 * |             vacuum            |         Lorentz glass         |
 * +-------------------------------+-------------------------------+
 * 0                               1                               2   x
 * @endverbatim
 */

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>

#include "mesh.hpp"
#include "oiseau.hpp"
#include "output.hpp"

namespace {
using namespace oiseau::dg;
using namespace wave_propagation;
using Solver = solver::LinearDG1D;

/// The instantaneous permittivity and permeability are both one across the domain.
double field_energy(const solver::State& state, const Integration::Matrix& mass) {
  double energy = 0.;
  for (std::size_t cell = 0; cell < state.groups.front().shape()[0]; ++cell) {
    energy += cell_energy(state, cell, mass, 1.);
  }
  return energy;
}

/// For zero damping the oscillator stores (P^2 + J^2 / omega0^2) / (2 delta_epsilon).
double oscillator_energy(const solver::State& state, const Integration::Matrix& mass,
                         const physics::LorentzParameters& material) {
  const auto& pole = state.auxiliary.front();
  enum Component : std::size_t { P, J };
  const double omega0 = material.omega0;
  double stored = 0.;
  for (std::size_t row = 0; row < pole.shape()[0]; ++row) {
    for (std::size_t i = 0; i < pole.shape()[1]; ++i) {
      for (std::size_t j = 0; j < pole.shape()[1]; ++j) {
        stored += mass(i, j) * (pole(row, i, P) * pole(row, j, P) +
                                pole(row, i, J) * pole(row, j, J) / (omega0 * omega0));
      }
    }
  }
  return stored / (2. * material.epsilon0 * material.delta_epsilon);
}

}  // namespace

int main() {
  const auto mesh = interface_mesh(100);
  const Space space(mesh, 4);

  const Field ey{"Ey"}, hz{"Hz"};
  const EquationSystem maxwell({ey, hz}, {dt(ey) == -dx(hz), dt(hz) == -dx(ey)});
  Problem problem(maxwell);
  constexpr physics::LorentzParameters glass{
      .omega0 = 20., .delta = 0., .delta_epsilon = 1.5, .epsilon0 = 1.};
  problem.add(mesh.region("glass"), physics::lorentz(ey, glass));

  // Both instantaneous wave speeds are one. Only the volume response differs.
  const Solver simulation(space, problem,
                          {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  const auto pulse = [](double x) { return std::exp(-400. * (x - 0.5) * (x - 0.5)); };
  auto state = simulation.initial_state(ey, pulse);
  simulation.set_initial_condition(state, hz, pulse);

  const auto mass = Integration(space).cell(0).mass();
  const double incident = field_energy(state, mass);
  constexpr std::size_t steps = 2000;
  oiseau::time::LSRK54 integrator;
  oiseau::time::run(integrator, simulation, state, 0., 1. / steps, steps);

  const double fields = field_energy(state, mass);
  const double stored = oscillator_energy(state, mass, glass);
  const double error = std::abs((fields + stored) / incident - 1.);
  std::cout << std::setprecision(10) << "Dispersive cells     "
            << state.auxiliary.front().shape()[0] << '\n'
            << "Field energy ratio   " << fields / incident << '\n'
            << "Pole energy ratio    " << stored / incident << '\n'
            << "Relative energy error " << error << '\n';
  return stored > 0. && error < 1e-5 ? 0 : 1;
}
