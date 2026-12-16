// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau.hpp"

namespace oiseau::dg {
namespace {
using DG = solver::LinearDG1D;
mesh::Mesh line(std::size_t count) {
  std::vector<double> points(count + 1);
  std::vector<std::vector<std::size_t>> cells;
  for (std::size_t i = 0; i < count; ++i) {
    points[i + 1] = static_cast<double>(i + 1) / static_cast<double>(count);
    cells.push_back({i, i + 1});
  }
  return {mesh::Topology(std::move(cells),
                         std::vector(count, mesh::get_cell_type(mesh::CellKind::Interval))),
          mesh::Geometry(std::move(points), 1)};
}

TEST(test_pml, independent_pole_instances_keep_their_own_displacement_in_the_layer) {
  const auto grid = line(2);
  const Space space(grid, 1);
  const mesh::Region all(0, "all", {0, 1}), left(1, "left", {0});
  const Field e{"E"}, h{"H"};
  Problem problem(EquationSystem({e, h}, {dt(e) == -dx(h), dt(h) == -dx(e)}));
  const auto pole = physics::debye(e, {.delta_epsilon = 1., .tau = 1., .epsilon0 = 1.});
  problem.add(all, pole);
  const auto second = physics::debye(e, {.delta_epsilon = 1., .tau = 1., .epsilon0 = 1.});
  problem.add(left, second);
  const auto pml = physics::upml_1d(problem.equations(), {.electric = e,
                                                          .magnetic = h,
                                                          .lower = {.5},
                                                          .upper = {1.},
                                                          .thickness = .5,
                                                          .sigma_max = 2.,
                                                          .order = 1});
  problem.add(left, pml);
  problem.add(all & left, physics::couple(pole, pml));
  problem.add(left, physics::couple(second, pml));
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 1.; })});
  auto state = solver.initial_state(e, [](double) { return 1.; });
  ASSERT_EQ(state.auxiliary.size(), 2u);
  state.auxiliary[0].fill(2.);
  state.auxiliary[1].fill(4.);
  const auto out = solver.rhs(state);
  EXPECT_DOUBLE_EQ(out.auxiliary[0](0, 0, 0), -1.);
  EXPECT_DOUBLE_EQ(out.auxiliary[1](0, 0, 0), -3.);
  for (std::size_t n = 0; n < 2; ++n) {
    const double x = space.element_groups()[0].nodes(0, n, 0);
    const double sigma = 4. * (.5 - x);
    EXPECT_NEAR(out.groups[0](0, n, 0), 4. - sigma * (1. + 2. + 4.), 1e-12);
    EXPECT_NEAR(out.groups[0](1, n, 0), 1., 1e-12);
  }
}

TEST(test_pml, cross_model_rates_are_ordered_and_sampled_once) {
  const auto grid = line(3);
  const Space space(grid, 2);
  const mesh::Region glass(1, "glass", {1, 2}), layer(2, "layer", {0, 1});
  EXPECT_EQ((glass & layer).cells().size(), 1u);
  const auto remaining = glass - layer;
  EXPECT_EQ(remaining.cells(), std::vector<std::size_t>{2});
  const Field e{"E"}, p{"P"}, r{"R"};
  const Parameter eps{"eps"};
  int calls = 0;
  const Coefficient sx{[&](double x) {
    ++calls;
    return x;
  }};
  Problem problem(EquationSystem({e}, {eps * dt(e) == 0. * e}));
  problem.material({{eps, 2.}});
  problem.add(glass & layer, {{r}, {dt(r) == sx * dt(p)}, {{e, -dt(r)}}});
  problem.add(glass, {{p}, {dt(p) == eps * e}, {}});
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 0.; })});
  ASSERT_EQ(calls, 3);
  const auto state = solver.initial_state(e, [](double) { return 3.; });
  auto out = solver.zero_state();
  auto workspace = solver.make_workspace();
  for (int k = 0; k < 2; ++k) {
    solver.rhs(state, out, workspace);
    for (std::size_t n = 0; n < 3; ++n) {
      const double x = space.element_groups()[0].nodes(1, n, 0);
      EXPECT_DOUBLE_EQ(out.groups[0](1, n, 0), -3. * x);
      EXPECT_DOUBLE_EQ(out.auxiliary[0](0, n, 0), 6. * x);
      EXPECT_DOUBLE_EQ(out.auxiliary[1](1, n, 0), 6.);
      EXPECT_DOUBLE_EQ(out.groups[0](2, n, 0), 0.);
    }
  }
  EXPECT_EQ(calls, 3);
}

TEST(test_pml, rejects_missing_or_cyclic_rates_and_invalid_layers) {
  const auto grid = line(2);
  const Space space(grid, 1);
  const mesh::Region all(0, "all", {0, 1}), left(1, "left", {0});
  const Field e{"E"}, h{"H"}, p{"P"}, r{"R"};
  Problem problem(EquationSystem({e, h}, {dt(e) == -dx(h), dt(h) == -dx(e)}));
  const auto build = [&](const Problem& prob) {
    return DG(space, prob, {.flux = DG::rusanov([](const auto&) { return 1.; })});
  };
  auto missing = problem;
  missing.add(all, {{r}, {dt(r) == dt(p)}, {}});
  missing.add(left, {{p}, {dt(p) == e}, {}});
  EXPECT_THROW(build(missing), std::invalid_argument);
  auto cyclic = problem;
  cyclic.add(all, {{r}, {dt(r) == dt(p)}, {}});
  cyclic.add(all, {{p}, {dt(p) == dt(r)}, {}});
  EXPECT_THROW(build(cyclic), std::invalid_argument);
  EXPECT_THROW(
      (void)physics::upml_1d(problem.equations(),
                             {.electric = e, .magnetic = h, .upper = {1.}, .thickness = -1.}),
      std::invalid_argument);
  const auto layer = physics::upml_1d(
      problem.equations(),
      {.electric = e, .magnetic = h, .upper = {.5}, .thickness = .5, .sigma_max = 1.});
  problem.add(left, layer);
  EXPECT_THROW((void)physics::couple(r, p, layer), std::invalid_argument);
  problem.add(all, physics::couple(e, p, layer));
  EXPECT_THROW(build(problem), std::invalid_argument);
}

TEST(test_pml, one_dimensional_overlap_integrates_only_missing_polarization) {
  const auto grid = line(3);
  const Space space(grid, 1);
  const mesh::Region glass(0, "glass", {0, 1}), layer(1, "layer", {1, 2});
  const Field e{"E"}, h{"H"};
  const Parameter eps{"epsilon"};
  Problem problem(EquationSystem({e, h}, {2. * (eps * dt(e)) == -dx(h), dt(h) == -dx(e)}));
  problem.material({{eps, 2.}});
  const auto pml = physics::upml_1d(problem.equations(), {.electric = e,
                                                          .magnetic = h,
                                                          .epsilon = eps,
                                                          .lower = {0.},
                                                          .upper = {1. / 3.},
                                                          .thickness = 1. / 3.,
                                                          .sigma_max = 3.,
                                                          .order = 1});
  problem.add(layer, pml);
  const auto drude = physics::drude(e, {.omega_p = 2., .gamma = 1., .epsilon0 = 1.});
  problem.add(glass, drude);
  const auto debye = physics::debye(e, {.delta_epsilon = 2., .tau = 1., .epsilon0 = 1.});
  problem.add(glass, debye);
  problem.add(glass & layer, physics::couple(drude, pml));
  problem.add(glass & layer, physics::couple(debye, pml));
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 1.; })});
  auto state = solver.initial_state(e, [](double) { return 1.; });
  ASSERT_EQ(state.auxiliary.size(), 3u);
  ASSERT_EQ(state.auxiliary[2].shape()[0], 1u);
  state.auxiliary[0].fill(2.);
  state.auxiliary[1].fill(1.);
  state.auxiliary[2].fill(3.);
  const auto out = solver.rhs(state);
  EXPECT_DOUBLE_EQ(out.auxiliary[2](0, 0, 0), 2.);
  for (std::size_t n = 0; n < 2; ++n) {
    const auto x = space.element_groups()[0].nodes(1, n, 0);
    const auto sigma = 9. * (x - 1. / 3.);
    EXPECT_NEAR(out.groups[0](0, n, 0), -.75, 1e-12);
    EXPECT_NEAR(out.groups[0](1, n, 0), (-3. - sigma * (4. + 1. + 3.)) / 4., 1e-12);
    EXPECT_NEAR(out.groups[0](2, n, 0), -3., 1e-12);
  }
}

TEST(test_pml, tm_corner_stretches_displacement_and_magnetic_induction) {
  using Solver = solver::LinearDG2D;
  mesh::Mesh grid{mesh::Topology({{0, 1, 2}}, {mesh::get_cell_type(mesh::CellKind::Triangle)}),
                  mesh::Geometry({{2, 3}, {3, 3}, {2, 4}})};
  const Space space(grid, 1);
  const mesh::Region layer(0, "layer", {0});
  const Field e{"Ez"}, x{"Hx"}, y{"Hy"}, m{"M"};
  const Parameter eps{"eps"}, mu{"mu"};
  Problem problem(EquationSystem(
      {e, x, y}, {eps * dt(e) == dx(y) - dy(x), mu * dt(x) == -dy(e), mu * dt(y) == dx(e)}));
  problem.material({{eps, 2.}, {mu, 3.}});
  const auto pole =
      physics::lorentz(e, {.omega0 = 2., .delta = .5, .delta_epsilon = 1., .epsilon0 = 1.});
  problem.add(layer, pole);
  problem.add(layer, {.fields = {m}, .equations = {dt(m) == x}, .couplings = {{x, -dt(m)}}});
  // Build the same layer explicitly from local terms, with no PML-specific solver code.
  auto manual = problem;
  const Field k{"Kz"}, gx{"Gx"}, gy{"Gy"};
  const auto p = manual.auxiliary()[0].model.fields.front();
  const Coefficient a{[](double x0, double) { return x0 - 1.; }};
  const Coefficient b{[](double, double y0) { return y0 - 1.; }};
  manual.add(layer, {.fields = {k, gx, gy},
                     .equations = {dt(k) == -a * b * eps * e - a * b * p,
                                   dt(gx) == -a * gx + a * (b - a) * (mu * x + m),
                                   dt(gy) == -b * gy + b * (a - b) * mu * y},
                     .couplings = {{e, k - (a + b) * (eps * e + p)},
                                   {x, gx - (b - a) * (mu * x + m)},
                                   {y, gy - (a - b) * mu * y}}});
  const auto pml = physics::upml_tm(problem.equations(), {.electric = e,
                                                          .magnetic = {x, y},
                                                          .epsilon = eps,
                                                          .mu = mu,
                                                          .lower = {0., 0.},
                                                          .upper = {1., 1.},
                                                          .thickness = 4.,
                                                          .sigma_max = 4.,
                                                          .order = 1});
  problem.add(layer, pml);
  problem.add(layer, physics::couple(pole, pml));
  problem.add(layer, physics::couple(x, m, pml));
  const Solver solver(space, problem, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  auto state = solver.zero_state();
  state.groups[0].fill(1.);
  state.auxiliary[0].fill(2.);
  state.auxiliary[1].fill(4.);
  state.auxiliary[2].fill(1.);
  const auto out = solver.rhs(state);
  const Solver reference(space, manual, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  const auto expected = reference.rhs(state);
  for (std::size_t n = 0; n < 3; ++n) {
    for (std::size_t i = 0; i < 3; ++i) {
      EXPECT_NEAR(out.groups[0](0, n, i), expected.groups[0](0, n, i), 1e-12);
      EXPECT_NEAR(out.auxiliary[2](0, n, i), expected.auxiliary[2](0, n, i), 1e-12);
    }
    const auto sx = space.element_groups()[0].nodes(0, n, 0) - 1.;
    const auto sy = space.element_groups()[0].nodes(0, n, 1) - 1.;
    // NodalDG TM corner equations with D_z = 4, B_x = 7, B_y = 3.
    EXPECT_NEAR(out.auxiliary[2](0, n, 0), -sx * sy * 4., 1e-12);
    EXPECT_NEAR(out.auxiliary[2](0, n, 1), -sx + sx * (sy - sx) * 7., 1e-12);
    EXPECT_NEAR(out.auxiliary[2](0, n, 2), -sy + sy * (sx - sy) * 3., 1e-12);
    EXPECT_NEAR(out.groups[0](0, n, 0), (-2. + 1. - (sx + sy) * 4.) / 2., 1e-12);
    EXPECT_NEAR(out.groups[0](0, n, 1), -(sy - sx) * 7. / 3., 1e-12);
    EXPECT_NEAR(out.groups[0](0, n, 2), (1. - (sx - sy) * 3.) / 3., 1e-12);
  }
}

TEST(test_pml, round_trip_amplitude_at_a_pec_wall) {
  const auto grid = line(40);
  const Space space(grid, 4);
  const Field e{"E"}, h{"H"};
  Problem problem(EquationSystem({e, h}, {dt(e) == -dx(h), dt(h) == -dx(e)}));
  problem.add(mesh::Region(1, "layer", {30, 31, 32, 33, 34, 35, 36, 37, 38, 39}),
              physics::upml_1d(problem.equations(), {.electric = e,
                                                     .magnetic = h,
                                                     .upper = {.75},
                                                     .thickness = .25,
                                                     .sigma_max = 16.,
                                                     .order = 3}));
  const DG solver(space, problem,
                  {.flux = DG::rusanov([](const auto&) { return 1.; }),
                   .boundary_state = [](auto, auto, auto exterior) { exterior[0] *= -1.; }});
  const auto pulse = [](double x) { return std::exp(-400. * (x - .5) * (x - .5)); };
  auto state = solver.initial_state(e, pulse);
  solver.set_initial_condition(state, h, pulse);
  time::RK4 rk;
  time::run(rk, solver, state, 0., .001, 1000);
  // Two passes give exp(-2 integral sigma dx). PEC reverses E.
  double error = 0.;
  for (std::size_t i = 10; i < 30; ++i)
    for (std::size_t n = 0; n < 5; ++n) {
      const auto x = space.element_groups()[0].nodes(i, n, 0);
      error = std::max(error, std::abs(state.groups[0](i, n, 0) + std::exp(-2.) * pulse(x)));
    }
  EXPECT_LT(error, 1e-5);
}

TEST(test_pml, three_dimensional_corner_uses_all_three_stretches) {
  using Solver = solver::LinearDG3D;
  mesh::Mesh grid{
      mesh::Topology({{0, 1, 2, 3}}, {mesh::get_cell_type(mesh::CellKind::Tetrahedron)}),
      mesh::Geometry({2, 3, 4, 3, 3, 4, 2, 4, 4, 2, 3, 5}, 3)};
  const Space space(grid, 1);
  const Field x{"Ex"}, y{"Ey"}, z{"Ez"}, u{"Hx"}, v{"Hy"}, w{"Hz"};
  Problem problem(
      EquationSystem({x, y, z, u, v, w},
                     {dt(x) == dy(w) - dz(v), dt(y) == dz(u) - dx(w), dt(z) == dx(v) - dy(u),
                      dt(u) == dz(y) - dy(z), dt(v) == dx(z) - dz(x), dt(w) == dy(x) - dx(y)}));
  const mesh::Region layer(0, "layer", {0});
  const auto pml = physics::upml_3d(problem.equations(), {.electric = {x, y, z},
                                                          .magnetic = {u, v, w},
                                                          .lower = {0., 0., 0.},
                                                          .upper = {1., 1., 1.},
                                                          .thickness = 4.,
                                                          .sigma_max = 4.,
                                                          .order = 1});

  const auto pole = physics::debye(y, {.delta_epsilon = 2., .tau = 1., .epsilon0 = 1.});
  problem.add(layer, pole);
  problem.add(layer, pml);
  problem.add(layer, physics::couple(pole, pml));
  const Solver solver(space, problem, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  auto state = solver.zero_state();
  state.groups[0].fill(1.);
  state.auxiliary[0].fill(2.);
  const auto out = solver.rhs(state);
  const auto& nodes = space.element_groups()[0].nodes;
  for (std::size_t n = 0; n < 4; ++n) {
    for (std::size_t i = 0; i < 6; ++i) {
      const double si = nodes(0, n, i % 3) - 1., sj = nodes(0, n, (i + 1) % 3) - 1.,
                   sk = nodes(0, n, (i + 2) % 3) - 1.;
      const double d = i == 1 ? 3. : 1.;
      EXPECT_NEAR(out.groups[0](0, n, i), (si - sj - sk) * d, 1e-12);
      EXPECT_NEAR(out.auxiliary[1](0, n, i), -(si - sj) * (si - sk) * d, 1e-12);
    }
  }
}

TEST(test_pml, te_maps_the_transverse_magnetic_component_to_z) {
  using Solver = solver::LinearDG2D;
  mesh::Mesh grid{mesh::Topology({{0, 1, 2}}, {mesh::get_cell_type(mesh::CellKind::Triangle)}),
                  mesh::Geometry({{2, 0}, {3, 0}, {2, 1}})};
  const Space space(grid, 1);
  const Field x{"Ex"}, y{"Ey"}, h{"Hz"};
  Problem problem(
      EquationSystem({x, y, h}, {dt(x) == dy(h), dt(y) == -dx(h), dt(h) == dy(x) - dx(y)}));
  problem.add(mesh::Region(1, "layer", {0}),
              physics::upml_te(problem.equations(), {.electric = {x, y},
                                                     .magnetic = h,
                                                     .lower = {0., 0.},
                                                     .upper = {1., 1.},
                                                     .thickness = 1.,
                                                     .sigma_max = 2.}));
  const Solver solver(space, problem, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  auto state = solver.zero_state();
  state.groups[0].fill(1.);
  const auto out = solver.rhs(state);
  EXPECT_NEAR(out.groups[0](0, 0, 0), 2., 1e-12);
  EXPECT_NEAR(out.groups[0](0, 0, 1), -2., 1e-12);
  EXPECT_NEAR(out.groups[0](0, 0, 2), -2., 1e-12);
  EXPECT_NEAR(out.auxiliary[0](0, 0, 0), -4., 1e-12);
}
}  // namespace
}  // namespace oiseau::dg
