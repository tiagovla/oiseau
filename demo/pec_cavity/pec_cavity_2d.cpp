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

  Mesh mesh{Topology({{0, 1, 4, 3}, {1, 2, 4}, {2, 5, 4}},
                     {CellKind::Quadrilateral, CellKind::Triangle, CellKind::Triangle}),
            oiseau::mesh::Geometry({{0, 0}, {1, 0}, {2, 0}, {0, 1}, {1, 1}, {2, 1}})};
  const Space space(mesh, 4);

  // TM Maxwell equations in vacuum with normalized permittivity and permeability.
  const Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  // clang-format off
  const EquationSystem equations({ez, hx, hy}, {
      dt(ez) == dx(hy) - dy(hx),
      dt(hx) == -dy(ez),
      dt(hy) == dx(ez),
  });  // clang-format on
  using Solver = solver::LinearDG2D;
  const Solver cavity(space, equations,
                      Solver::Policies{
                          .flux = pec_cavity::tm_upwind_flux,
                          .boundary_state = pec_cavity::pec_wall_tm,
                          .face_integration = solver::FaceIntegration::Nodal,
                      });

  const auto initial = cavity.initial_state(ez, [](double x, double y) {
    return std::sin(std::numbers::pi * x / 2.0) * std::sin(std::numbers::pi * y);
  });

  const double half_period = 2.0 / std::sqrt(5.0);
  constexpr std::size_t steps = 256;
  oiseau::time::RK4 rk4;
  auto state = initial;
  oiseau::time::run(rk4, cavity, state, 0.0, half_period / steps, steps);

  return pec_cavity::report_half_period_error(equations, ez, state, initial);
}
