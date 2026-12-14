// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cmath>
#include <cstddef>
#include <span>

#include "mesh.hpp"
#include "oiseau.hpp"
#include "output.hpp"

namespace {

double gaussian(double offset) { return std::exp(-400.0 * offset * offset); }

}  // namespace

int main() {
  using namespace oiseau::dg;
  using namespace dielectric_interface;
  using Solver = solver::LinearDG1D;

  auto mesh = interface_mesh(100);
  const Space space(mesh, 4);
  const Field ey{"Ey"}, hz{"Hz"};
  const Parameter eps{"epsilon"}, mu{"mu"};
  const EquationSystem maxwell({ey, hz}, {eps * dt(ey) == -dx(hz), mu * dt(hz) == -dx(ey)});

  const Material vacuum{{eps, 1.0}, {mu, 1.0}};
  const Material glass{{eps, 4.0}, {mu, 1.0}};
  Problem problem(maxwell);
  problem.material(vacuum);
  problem.material(mesh.region("glass"), glass);

  // Match tangential fields using the impedances on both sides of each face.
  const auto upwind = [eps, mu](const Solver::FaceSample& face, std::span<double> flux) {
    const auto& m = face.interior_material();
    const auto& p = face.exterior_material();
    const double zm = std::sqrt(m[mu] / m[eps]);
    const double zp = std::sqrt(p[mu] / p[eps]);
    flux[Ey] =
        (zm * face.interior_flux(Ey) + zp * face.exterior_flux(Ey) - face.jump(Ey)) / (zm + zp);
    flux[Hz] =
        (zp * face.interior_flux(Hz) + zm * face.exterior_flux(Hz) - zm * zp * face.jump(Hz)) /
        (zm + zp);
  };
  const Solver simulation(mesh, space, problem, {.flux = upwind});

  // A right-going wave in normalized vacuum has H = E.
  const auto pulse = [](double x) { return gaussian(x - 0.5); };
  auto state = simulation.initial_state(ey, pulse);
  simulation.set_initial_condition(state, hz, pulse);
  const auto initial = state;
  constexpr std::size_t steps = 2000;
  oiseau::time::LSRK54 integrator;
  oiseau::time::run(integrator, simulation, state, 0.0, 1.0 / steps, steps);

  return check_solution(mesh, space, gaussian, initial, state);
}
