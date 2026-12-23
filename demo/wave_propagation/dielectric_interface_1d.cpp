// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

/**
 * @file
 * @brief Split a Gaussian pulse into reflected and transmitted waves at x = 1.
 * @details Glass has four times the permittivity of vacuum. At t = 1 the two
 * pulses should carry 1/9 and 8/9 of the incident energy, respectively.
 *
 * @verbatim
 * +-------------------------------+-------------------------------+
 * |             vacuum            |        dielectric glass       |
 * +-------------------------------+-------------------------------+
 * 0                               1                               2   x
 * @endverbatim
 */

#include <cmath>
#include <cstddef>
#include <iostream>
#include <span>

#include "mesh.hpp"
#include "oiseau.hpp"
#include "output.hpp"

namespace {
using namespace oiseau::dg;
using namespace wave_propagation;
using Solver = solver::LinearDG1D;

double gaussian(double offset) { return std::exp(-400.0 * offset * offset); }

/// Match tangential fields using the impedances on both sides of each face.
Solver::NumericalFlux interface_flux(Parameter eps, Parameter mu) {
  return [eps, mu](const Solver::FaceSample& face, std::span<double> flux) {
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

}  // namespace

int main() {
  const auto mesh = interface_mesh(100);
  const Space space(mesh, 4);

  const Field ey{"Ey"}, hz{"Hz"};
  const Parameter eps{"epsilon"}, mu{"mu"};
  const EquationSystem maxwell({ey, hz}, {eps * dt(ey) == -dx(hz), mu * dt(hz) == -dx(ey)});

  const Material vacuum{{eps, 1.0}, {mu, 1.0}};
  const Material glass{{eps, 4.0}, {mu, 1.0}};
  Problem problem(maxwell);
  problem.material(vacuum);
  problem.material(mesh.region("glass"), glass);
  std::cout << problem.describe() << '\n';

  const Solver simulation(space, problem, {.flux = interface_flux(eps, mu)});

  // A right-going wave in normalized vacuum has H = E.
  const auto pulse = [](double x) { return gaussian(x - 0.5); };
  auto state = simulation.initial_state(ey, pulse);
  simulation.set_initial_condition(state, hz, pulse);
  const auto initial = state;

  constexpr std::size_t steps = 2000;
  oiseau::time::LSRK54 integrator;
  oiseau::time::run(integrator, simulation, state, 0.0, 1.0 / steps, steps);

  return check_dielectric_solution(space, gaussian, initial, state);
}
