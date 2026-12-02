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

  Mesh mesh{
      Topology({{0, 1, 2, 3, 4, 5, 6, 7}}, {CellKind::Hexahedron}),
      oiseau::mesh::Geometry({
          {0, 0, 0},
          {1, 0, 0},
          {1, 1, 0},
          {0, 1, 0},
          {0, 0, 1},
          {1, 0, 1},
          {1, 1, 1},
          {0, 1, 1},
      }),
  };
  const Space space(mesh, 4);

  const Field ex{"Ex"}, ey{"Ey"}, ez{"Ez"}, hx{"Hx"}, hy{"Hy"}, hz{"Hz"};

  // clang-format off
  const EquationSystem equations({ex, ey, ez, hx, hy, hz}, {
      dt(ex) == dy(hz) - dz(hy),
      dt(ey) == dz(hx) - dx(hz),
      dt(ez) == dx(hy) - dy(hx),
      dt(hx) == dz(ey) - dy(ez),
      dt(hy) == dx(ez) - dz(ex),
      dt(hz) == dy(ex) - dx(ey),
  });  // clang-format on
  using Solver = solver::LinearDG3D;
  const Solver cavity(mesh, space, equations,
                      Solver::Policies{
                          .numerical_flux = Solver::rusanov([](const auto&) { return 1.0; }),
                          .boundary_state = pec_cavity::pec_wall_3d,
                          .collocate_faces = false,
                      });

  const auto initial = cavity.initial_state(ez, [](double x, double y, double) {
    return std::sin(std::numbers::pi * x) * std::sin(std::numbers::pi * y);
  });

  const double half_period = 1.0 / std::sqrt(2.0);
  constexpr std::size_t steps = 256;
  oiseau::time::RK4 rk4;
  auto state = initial;
  oiseau::time::run(rk4, cavity, state, 0.0, half_period / steps, steps);

  return pec_cavity::report_half_period_error(equations, ez, state, initial);
}
