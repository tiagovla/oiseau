// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <xtensor/core/xmath.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/physics/plane_wave.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/dg/tfsf.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/region.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/time/lsrk54.hpp"
#include "oiseau/time/rk4.hpp"
#include "oiseau/time/run.hpp"

namespace oiseau::dg {
namespace {
using LineSolver = solver::LinearDG1D;
using PlaneSolver = solver::LinearDG2D;

mesh::Mesh line_mesh(std::size_t cells) {
  std::vector<double> coordinates;
  std::vector<std::vector<std::size_t>> connectivity;
  std::vector<mesh::CellType> types(cells, mesh::get_cell_type(mesh::CellKind::Interval));
  coordinates.reserve(cells + 1);
  connectivity.reserve(cells);
  for (std::size_t i = 0; i <= cells; ++i) {
    coordinates.push_back(-4.0 + 8.0 * static_cast<double>(i) / static_cast<double>(cells));
    if (i != cells) connectivity.push_back({i, i + 1});
  }
  return {mesh::Topology(std::move(connectivity), std::move(types)),
          mesh::Geometry(std::move(coordinates), 1)};
}

mesh::Mesh square_mesh() {
  std::vector<double> xy;
  std::vector<std::vector<std::size_t>> cells;
  for (std::size_t j = 0; j <= 4; ++j) {
    for (std::size_t i = 0; i <= 4; ++i) {
      xy.insert(xy.end(), {0.25 * i - 0.5, 0.25 * j - 0.5});
      const auto v = 5 * j + i;
      if (i < 4 && j < 4) cells.push_back({v, v + 1, v + 6, v + 5});
    }
  }
  const auto quad = mesh::get_cell_type(mesh::CellKind::Quadrilateral);
  return {mesh::Topology(std::move(cells), std::vector<mesh::CellType>(16, quad)),
          mesh::Geometry(std::move(xy), 2)};
}

mesh::Mesh curved_split_rectangle() {
  // A closed interior quad meets two smaller quads on its curved right face.
  const std::array<std::array<int, 4>, 6> extents{
      {{2, 4, 2, 6}, {0, 2, 2, 6}, {2, 4, 0, 2}, {2, 4, 6, 8}, {4, 6, 2, 4}, {4, 6, 4, 6}}};
  std::map<std::pair<int, int>, std::size_t> vertex_ids;
  std::vector<double> coordinates;
  const auto vertex = [&](int ix, int iy) {
    const auto key = std::pair{ix, iy};
    if (const auto found = vertex_ids.find(key); found != vertex_ids.end()) return found->second;
    const double x = 0.5 * static_cast<double>(ix);
    const double y = 0.5 * static_cast<double>(iy);
    const double warp = 0.12 * (y - 2.0) * (y - 2.0);
    const double physical_x = x + (x <= 2.0 ? 0.5 * x : 3.0 - x) * warp;
    const auto id = vertex_ids.size();
    vertex_ids.emplace(key, id);
    coordinates.insert(coordinates.end(), {physical_x, y});
    return id;
  };

  std::vector<std::vector<std::size_t>> cells;
  std::vector<std::vector<std::size_t>> geometry_nodes;
  for (const auto [x0, x1, y0, y1] : extents) {
    cells.push_back({vertex(x0, y0), vertex(x1, y0), vertex(x1, y1), vertex(x0, y1)});
    auto& nodes = geometry_nodes.emplace_back();
    for (int j = 0; j <= 2; ++j) {
      for (int i = 0; i <= 2; ++i) {
        nodes.push_back(vertex(x0 + (x1 - x0) * i / 2, y0 + (y1 - y0) * j / 2));
      }
    }
  }
  std::vector<mesh::CellType> types(6, mesh::get_cell_type(mesh::CellKind::Quadrilateral));
  return {mesh::Topology(std::move(cells), std::move(types)),
          mesh::Geometry(std::move(coordinates), 2, std::move(geometry_nodes))};
}

double pulse(double time) {
  if (time <= 0.0 || time >= 1.0) return 0.0;
  const double value = std::sin(std::numbers::pi * time);
  return value * value * value * value;
}

TEST(test_tfsf, constant_incident_traces_cancel_for_both_propagation_directions) {
  const auto mesh = line_mesh(4);
  const Space space(mesh, 2);
  const Field ey{"Ey"}, hz{"Hz"};
  const EquationSystem equations({ey, hz}, {dt(ey) == -dx(hz), dt(hz) == -dx(ey)});
  const auto interface = mesh::Region(1, "total", {1, 2});

  for (const double direction : {-1.0, 1.0}) {
    for (const auto mode : {solver::FaceIntegration::Nodal, solver::FaceIntegration::Quadrature}) {
      Problem problem(equations);
      problem.add(interface,
                  TFSF{IncidentField{.fields = {ey, hz},
                                     .evaluate = [direction](double, std::span<const double>,
                                                             std::span<double> values) {
                                       values[0] = 1.0;
                                       values[1] = direction;
                                     }}});
      const LineSolver solver(
          space, problem,
          {.flux = LineSolver::rusanov([](const auto&) { return 1.0; }), .face_integration = mode});
      auto state = solver.zero_state();
      for (const auto row : interface.cells()) {
        for (std::size_t node = 0; node < state.groups.front().shape(1); ++node) {
          state.groups.front()(row, node, 0) = 1.;
          state.groups.front()(row, node, 1) = direction;
        }
      }
      const auto before = state.groups;
      const auto rhs = solver.rhs(0.0, state);
      EXPECT_EQ(state.groups, before);
      for (double value : rhs.groups.front()) EXPECT_NEAR(value, 0., 1e-12);
      EXPECT_THROW(solver.rhs(state), std::logic_error);
    }
  }
}

TEST(test_tfsf, timed_rhs_receives_stage_times_and_reuses_workspace) {
  const auto mesh = line_mesh(3);
  const Space space(mesh, 1);
  const Field ey{"Ey"}, hz{"Hz"};
  const EquationSystem equations({ey, hz}, {dt(ey) == -dx(hz), dt(hz) == -dx(ey)});
  const mesh::Region total(1, "total", {1});
  std::vector<double> sampled_times;
  Problem problem(equations);
  problem.add(total,
              TFSF{IncidentField{.fields = {ey, hz},
                                 .evaluate = [&sampled_times](double time, std::span<const double>,
                                                              std::span<double> values) {
                                   sampled_times.push_back(time);
                                   values[0] = time;
                                   values[1] = time;
                                 }}});
  const LineSolver solver(space, problem,
                          {.flux = LineSolver::rusanov([](const auto&) { return 1.0; })});
  auto state = solver.zero_state();
  auto output = solver.zero_state();
  auto workspace = solver.make_workspace();
  solver.rhs(0.2, state, output, workspace);
  // Two interfaces, each visited from both sides.
  EXPECT_EQ(sampled_times, std::vector<double>(4, 0.2));
  EXPECT_EQ(output.groups, solver.rhs(0.2, state).groups);
  solver.rhs(0.65, state, output, workspace);
  EXPECT_EQ(output.groups, solver.rhs(0.65, state).groups);
  EXPECT_THROW(solver.rhs(state, output, workspace), std::logic_error);
  EXPECT_THROW(solver.rhs(std::numeric_limits<double>::infinity(), state), std::invalid_argument);

  sampled_times.clear();
  time::RK4::step(solver, state, 0.2, 0.1);
  ASSERT_EQ(sampled_times.size(), 16);
  constexpr std::array times{0.2, 0.25, 0.25, 0.3};
  for (std::size_t i = 0; i < sampled_times.size(); ++i)
    EXPECT_NEAR(sampled_times[i], times[i / 4], 1e-14);

  sampled_times.clear();
  time::LSRK54::step(solver, state, 0.2, 0.1);
  ASSERT_EQ(sampled_times.size(), 20);
  EXPECT_EQ(sampled_times.front(), 0.2);
  for (std::size_t i = 4; i < sampled_times.size(); i += 4) {
    EXPECT_GT(sampled_times[i], sampled_times[i - 1]);
    EXPECT_LT(sampled_times[i], 0.3);
  }
}

TEST(test_tfsf, pulse_crosses_the_interface_in_both_directions) {
  const auto mesh = line_mesh(48);
  const Space space(mesh, 3);
  const Field ey{"Ey"}, hz{"Hz"};
  const EquationSystem equations({ey, hz}, {dt(ey) == -dx(hz), dt(hz) == -dx(ey)});
  std::vector<std::size_t> cells(24);
  std::iota(cells.begin(), cells.end(), 12);
  const mesh::Region total(1, "total", cells);  // [-2,2]
  const auto& nodes = space.element_groups().front().nodes;
  for (const double direction : {-1.0, 1.0}) {
    const double origin = -2.0 * direction;
    Problem problem(equations);
    problem.add(total, TFSF{physics::plane_wave_1d({.electric = ey,
                                                    .magnetic = hz,
                                                    .direction = {direction},
                                                    .origin = {origin},
                                                    .waveform = pulse})});
    const LineSolver solver(space, problem,
                            {.flux = LineSolver::rusanov([](const auto&) { return 1.0; })});
    auto state = solver.zero_state();
    time::RK4 rk4;
    const auto t = time::run(rk4, solver, state, 0., 0.01, 440);
    double error = 0.;
    for (std::size_t row = 0; row < nodes.shape(0); ++row) {
      for (std::size_t node = 0; node < nodes.shape(1); ++node) {
        const double exact = std::ranges::contains(cells, row)
                                 ? pulse(t - direction * (nodes(row, node, 0) - origin))
                                 : 0.;
        const auto& values = state.groups.front();
        error = std::max({error, std::abs(values(row, node, 0) - exact),
                          std::abs(values(row, node, 1) - direction * exact)});
      }
    }
    RecordProperty(direction > 0 ? "right_error" : "left_error", std::to_string(error));
    EXPECT_LT(error, 0.006);
  }
}

TEST(test_tfsf, oblique_tm_leakage_decreases_with_solution_order) {
  const auto mesh = square_mesh();
  const Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  Problem problem(EquationSystem({ez, hx, hy},
                                 {dt(ez) == dx(hy) - dy(hx), dt(hx) == -dy(ez), dt(hy) == dx(ez)}));
  const mesh::Region total(1, "total", {5, 6, 9, 10});
  // Suppress incoming waves at the outer edges of the small scattered-field buffer.
  problem.boundary_state([](auto, auto, auto exterior) { std::ranges::fill(exterior, 0.); });
  problem.add(total, TFSF{physics::plane_wave_tm({.electric = ez,
                                                  .magnetic = {hx, hy},
                                                  .direction = {0.8, 0.6},
                                                  .origin = {-0.25, -0.25},
                                                  .waveform = pulse})});
  const auto errors = [&](unsigned order) {
    const Space space(mesh, order);
    const PlaneSolver solver(space, problem,
                             {.flux = PlaneSolver::rusanov([](const auto&) { return 1.; })});
    auto state = solver.zero_state();
    time::RK4 rk4;
    const auto t = time::run(rk4, solver, state, 0., 0.01, 85);
    double inside = 0., outside = 0.;
    const auto& nodes = space.element_groups().front().nodes;
    const auto& u = state.groups.front();
    for (std::size_t row = 0; row < nodes.shape(0); ++row) {
      const bool tf = std::ranges::contains(total.cells(), row);
      for (std::size_t n = 0; n < nodes.shape(1); ++n) {
        const double e =
            tf ? pulse(t - 0.8 * (nodes(row, n, 0) + 0.25) - 0.6 * (nodes(row, n, 1) + 0.25)) : 0.;
        auto& error = tf ? inside : outside;
        error = std::max({error, std::abs(u(row, n, 0) - e), std::abs(u(row, n, 1) - 0.6 * e),
                          std::abs(u(row, n, 2) + 0.8 * e)});
      }
    }
    return std::pair{inside, outside};
  };
  const auto coarse = errors(2);
  const auto fine = errors(4);
  RecordProperty("total_error", std::to_string(fine.first));
  RecordProperty("sf_error", std::to_string(fine.second));
  EXPECT_LT(fine.first, coarse.first / 5);
  EXPECT_LT(fine.second, coarse.second / 5);
  EXPECT_LT(fine.first, 0.002);
  EXPECT_LT(fine.second, 0.001);
}

TEST(test_tfsf, three_dimensional_linear_wave_has_exact_rhs_on_both_sides) {
  // A linear wave is represented exactly even at p=1. Every SF derivative must vanish.
  std::vector<double> xyz;
  std::vector<std::vector<std::size_t>> cells;
  for (std::size_t k = 0; k < 4; ++k) {
    for (std::size_t j = 0; j < 4; ++j) {
      for (std::size_t i = 0; i < 4; ++i) {
        xyz.insert(xyz.end(), {double(i), double(j), double(k)});
        const auto v = i + 4 * j + 16 * k;
        if (i < 3 && j < 3 && k < 3) {
          cells.push_back({v, v + 1, v + 5, v + 4, v + 16, v + 17, v + 21, v + 20});
        }
      }
    }
  }
  const auto hex = mesh::get_cell_type(mesh::CellKind::Hexahedron);
  const mesh::Mesh domain{mesh::Topology(std::move(cells), std::vector<mesh::CellType>(27, hex)),
                          mesh::Geometry(std::move(xyz), 3)};
  const Space space(domain, 1);
  const Field ex{"Ex"}, ey{"Ey"}, ez{"Ez"}, hx{"Hx"}, hy{"Hy"}, hz{"Hz"};
  Problem problem(EquationSystem(
      {ex, ey, ez, hx, hy, hz},
      {dt(ex) == dy(hz) - dz(hy), dt(ey) == dz(hx) - dx(hz), dt(ez) == dx(hy) - dy(hx),
       dt(hx) == dz(ey) - dy(ez), dt(hy) == dx(ez) - dz(ex), dt(hz) == dy(ex) - dx(ey)}));
  constexpr std::size_t center = 13;
  problem.add({1, "center", {center}},
              TFSF{physics::plane_wave_3d({.electric = {ex, ey, ez},
                                           .magnetic = {hx, hy, hz},
                                           .direction = {1., 0., 0.},
                                           .polarization = {0., 1., 0.},
                                           .waveform = [](double t) { return t; }})});
  using Solver = solver::LinearDG3D;
  for (const auto mode : {solver::FaceIntegration::Nodal, solver::FaceIntegration::Quadrature}) {
    const Solver solver(
        space, problem,
        {.flux = Solver::rusanov([](auto) { return 1.; }), .face_integration = mode});
    auto state = solver.zero_state();
    auto expected = solver.zero_state();
    constexpr double time = 1.25;
    const auto& nodes = space.element_groups().front().nodes;
    for (std::size_t n = 0; n < nodes.shape(1); ++n) {
      for (const auto component : {1, 5}) {
        state.groups.front()(center, n, component) = time - nodes(center, n, 0);
        expected.groups.front()(center, n, component) = 1.;
      }
    }
    const auto rhs = solver.rhs(time, state);
    EXPECT_TRUE(xt::allclose(rhs.groups.front(), expected.groups.front(), 0., 1e-12));
  }
}

TEST(test_tfsf, curved_split_interface_samples_the_physical_face_with_mixed_orders) {
  const auto mesh = curved_split_rectangle();
  const Space space(mesh, {1, 2, 1, 2, 1, 2});
  const Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  const EquationSystem equations({ez, hx, hy},
                                 {dt(ez) == dx(hy) - dy(hx), dt(hx) == -dy(ez), dt(hy) == dx(ez)});
  std::vector<std::array<double, 2>> samples;
  Problem problem(equations);
  problem.add(mesh::Region(1, "total", {0}),
              TFSF{IncidentField{.fields = {ez, hx, hy},
                                 .evaluate = [&samples](double, std::span<const double> point,
                                                        std::span<double> values) {
                                   samples.push_back({point[0], point[1]});
                                   std::fill(values.begin(), values.end(), 0.0);
                                   values[0] = 1.0;
                                 }}});
  const auto evaluate = [&](solver::FaceIntegration mode) {
    samples.clear();
    const PlaneSolver solver(space, problem,
                             {.flux = PlaneSolver::rusanov([](const auto&) { return 1.0; }),
                              .face_integration = mode,
                              .face_matching = FaceMatching::Geometric});
    return solver.rhs(0.0, solver.zero_state());
  };
  const auto quadrature = evaluate(solver::FaceIntegration::Quadrature);
  const auto quadrature_points = samples;
  const auto nodal = evaluate(solver::FaceIntegration::Nodal);
  EXPECT_EQ(samples, quadrature_points);
  EXPECT_EQ(nodal.groups, quadrature.groups);

  ASSERT_GE(samples.size(), 4u);
  bool sampled_lower_patch = false;
  bool sampled_upper_patch = false;
  for (const auto [x, y] : samples) {
    if (x > 1.8 && y > 1.0 && y < 3.0) {
      EXPECT_GE(y, 1.0);
      EXPECT_LE(y, 3.0);
      EXPECT_NEAR(x, 2.0 + 0.12 * (y - 2.0) * (y - 2.0), 1e-12);
      sampled_lower_patch |= y < 2.0;
      sampled_upper_patch |= y > 2.0;
    }
  }
  EXPECT_TRUE(sampled_lower_patch);
  EXPECT_TRUE(sampled_upper_patch);
}
}  // namespace
}  // namespace oiseau::dg
