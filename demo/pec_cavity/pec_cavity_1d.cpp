// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cmath>
#include <cstddef>
#include <numbers>

#include "oiseau.hpp"
#include "oiseau/utils/logging.hpp"
#include "output.hpp"
#include "physics.hpp"

int main(int argc, char** argv) {
  oiseau::logging::init(argc, argv);
  using namespace oiseau::dg;
  using namespace oiseau::mesh;

  Mesh mesh{Topology({{0, 1}, {1, 2}}, {CellKind::Interval, CellKind::Interval}),
            oiseau::mesh::Geometry({{0}, {1}, {2}})};
  const Space space(mesh, {3, 4});

  const Field ez{"Ez"}, hy{"Hy"};
  const EquationSystem equations({ez, hy}, {dt(ez) == dx(hy), dt(hy) == dx(ez)});
  using Solver = solver::LinearDG1D;
  const Solver cavity(mesh, space, equations,
                      Solver::Policies{
                          .numerical_flux = Solver::rusanov([](const auto&) { return 1.0; }),
                          .boundary_state = pec_cavity::pec_wall_1d,
                          .collocate_faces = false,
                      });

  const auto initial =
      cavity.initial_state(ez, [](double x) { return std::sin(std::numbers::pi * x / 2.0); });

  constexpr double half_period = 2.0;
  constexpr std::size_t steps = 256;
  oiseau::time::RK4 rk4;
  auto state = initial;
  oiseau::time::run(rk4, cavity, state, 0.0, half_period / steps, steps);

  return pec_cavity::report_half_period_error(equations, ez, state, initial);
}
