// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

#include "oiseau.hpp"

namespace oiseau::dg {
namespace {
using DG = solver::LinearDG1D;

mesh::Mesh line() {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh grid{mesh::Topology({{0, 1}, {1, 2}, {2, 3}}, {interval, interval, interval}),
                  mesh::Geometry({0, 1, 2, 3}, 1)};
  grid.add_region("glass", {1, 2});
  return grid;
}

TEST(test_ade, overlap_sources_target_scaled_auxiliary_equations_before_rate_expansion) {
  const auto grid = line();
  const Space space(grid, 1);
  const Field e{"E"}, p{"P"}, k{"K"};
  const auto& glass = grid.region("glass");
  const mesh::Region layer(0, "layer", {0, 1});
  Problem problem(EquationSystem({e}, {2. * dt(e) == 0. * e}));
  problem.add(glass & layer, {.couplings = {{k, 3. * p}, {e, -p}}});
  problem.add(layer, {{k}, {2. * dt(k) == e}, {{e, -dt(k)}}});
  problem.add(glass, {{p}, {dt(p) == e}, {}});
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 0.; })});
  auto state = solver.initial_state(e, [](double) { return 2.; });
  solver.set_initial_condition(state, p, [](double) { return 4.; });
  const auto out = solver.rhs(state);
  ASSERT_EQ(out.auxiliary.size(), 2u);
  EXPECT_DOUBLE_EQ(out.auxiliary[0](0, 0, 0), 1.);
  EXPECT_DOUBLE_EQ(out.auxiliary[0](1, 0, 0), 7.);
  EXPECT_DOUBLE_EQ(out.groups[0](0, 0, 0), -.5);
  EXPECT_DOUBLE_EQ(out.groups[0](1, 0, 0), -5.5);
  EXPECT_DOUBLE_EQ(out.groups[0](2, 0, 0), 0.);
}

TEST(test_ade, stateless_terms_and_zero_rates_preserve_slot_mapping) {
  const auto grid = line();
  const Space space(grid, 1);
  const Field e{"E"}, p{"P"}, q{"Q"};
  Problem problem(EquationSystem({e}, {dt(e) == 0. * e}));
  const auto& glass = grid.region("glass");
  problem.add(glass, {.couplings = {{.target = e, .contribution = -e}}});
  problem.add(glass, {.fields = {p, q},
                      .equations = {dt(p) == 0. * dt(p) + e, dt(q) == p - p},
                      .couplings = {{.target = e, .contribution = -dt(p)}}});
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 0.; })});
  ASSERT_EQ(solver.auxiliary_blocks().size(), 1u);
  EXPECT_EQ(solver.auxiliary_blocks()[0].assignment, 1u);
  auto input = solver.initial_state(e, [](double) { return 2.; });
  auto output = solver.zero_state();
  output.auxiliary[0].fill(42.);
  auto workspace = solver.make_workspace();
  solver.rhs(input, output, workspace);
  EXPECT_DOUBLE_EQ(output.groups[0](1, 0, 0), -4.);
  EXPECT_DOUBLE_EQ(output.auxiliary[0](0, 0, 0), 2.);
  EXPECT_DOUBLE_EQ(output.auxiliary[0](0, 0, 1), 0.);
}

TEST(test_ade, weighted_rate_chains_share_samples_across_disjoint_rows) {
  const auto grid = line();
  const Space space(grid, 2);
  const Field e{"E"}, p{"P"}, q{"Q"};
  int calls = 0;
  const Coefficient weight{[&](double x) {
    ++calls;
    return x;
  }};
  Problem problem(EquationSystem({e}, {dt(e) == 0. * e}));
  problem.add(mesh::Region(0, "ends", {0, 2}),
              {.fields = {q, p},
               .equations = {dt(q) == weight * dt(p), 2. * dt(p) == weight * e},
               .couplings = {{.target = e, .contribution = -dt(q)}}});
  const DG solver(space, problem, {.flux = DG::rusanov([](const auto&) { return 0.; })});
  EXPECT_EQ(calls, 6);
  const auto out = solver.rhs(solver.initial_state(e, [](double) { return 2.; }));
  for (const auto row : {0u, 2u}) {
    for (std::size_t n = 0; n < 3; ++n) {
      const double x = space.element_groups()[0].nodes(row, n, 0);
      EXPECT_DOUBLE_EQ(out.groups[0](row, n, 0), -x * x);
      EXPECT_DOUBLE_EQ(out.auxiliary[0](row / 2, n, 1), x);
    }
  }
  EXPECT_EQ(calls, 6);
}

TEST(test_ade, copied_instances_reject_unqualified_cross_model_rates) {
  const auto grid = line();
  const Space space(grid, 1);
  const Field e{"E"}, p{"P"}, q{"Q"};
  Problem problem(EquationSystem({e}, {dt(e) == 0. * e}));
  const auto& glass = grid.region("glass");
  const ADE pole{
      .fields = {p}, .equations = {dt(p) == e}, .couplings = {{.target = e, .contribution = -p}}};
  problem.add(glass, pole);
  problem.add(glass, pole);
  const auto build = [&] {
    return DG(space, problem, {.flux = DG::rusanov([](const auto&) { return 0.; })});
  };
  const auto solver = build();
  const auto state = solver.initial_state(p, [](double) { return 2.; });
  const auto rhs = solver.rhs(state);
  EXPECT_DOUBLE_EQ(rhs.groups[0](1, 0, 0), -4.);
  problem.add(glass, {.fields = {q}, .equations = {dt(q) == dt(p)}, .couplings = {}});
  EXPECT_THROW(build(), std::invalid_argument);
}

TEST(test_ade, local_fields_follow_active_rows_and_stay_out_of_faces) {
  const auto grid = line();
  const Space space(grid, {1, 2, 1});
  const Field e{"E"}, h{"H"}, p{"P"}, j{"J"};
  const Parameter eps{"eps"};
  Problem problem(EquationSystem({e, h}, {dt(h) == -dx(e), 2. * (eps * dt(e)) == -dx(h)}));
  problem.material({{eps, 1.}});
  const auto& glass = grid.region("glass");
  problem.material(glass, {{eps, 4.}});
  problem.add(glass, ADE{.fields = {p, j},
                         .equations = {dt(j) == 3. * e - 2. * j - p, dt(p) == j},
                         .couplings = {{.target = e, .contribution = -j}}});
  const auto flux = [](const auto& face, auto out) {
    ASSERT_EQ(out.size(), 2u);
    ASSERT_EQ(face.interior_trace.size(), 2u);
    ASSERT_EQ(face.exterior_trace.size(), 2u);
    out[0] = face.average_flux(0);
    out[1] = face.average_flux(1);
  };
  for (bool nodal : {true, false}) {
    const DG solver(space, problem, {.flux = flux, .collocate_faces = nodal});
    const auto blocks = solver.auxiliary_blocks();
    ASSERT_EQ(blocks.size(), 2u);
    auto u = solver.initial_state(e, [](double x) { return x; });
    solver.set_initial_condition(u, h, [](double x) { return 2. * x; });
    solver.set_initial_condition(u, j, [](double x) { return 1. + x; });
    auto out = solver.zero_state();
    auto scratch = solver.make_workspace();
    solver.rhs(u, out, scratch);
    for (std::size_t g = 0; g < blocks.size(); ++g) {
      ASSERT_EQ(blocks[g].group_index, g);
      ASSERT_EQ(blocks[g].rows.size(), 1u);
      const auto row = blocks[g].rows.front();
      ASSERT_EQ(row, g == 0 ? 1u : 0u);
      ASSERT_EQ(u.auxiliary[g].shape()[0], 1u);
      const auto& nodes = space.element_groups()[g].nodes;
      for (std::size_t n = 0; n < nodes.shape()[1]; ++n) {
        const double x = nodes(row, n, 0);
        EXPECT_NEAR(out.groups[g](row, n, 0), (-2. - (1. + x)) / 8., 1e-12);
        EXPECT_NEAR(out.groups[g](row, n, 1), -1., 1e-12);
        EXPECT_NEAR(out.auxiliary[g](0, n, 0), 1. + x, 1e-12);
        EXPECT_NEAR(out.auxiliary[g](0, n, 1), x - 2., 1e-12);
      }
    }
    EXPECT_NEAR(out.groups[0](0, 0, 0), -1., 1e-12);
    solver.rhs(solver.zero_state(), out, scratch);
    for (const auto& values : out.auxiliary) {
      for (double v : values) EXPECT_EQ(v, 0.);
    }
  }
}

TEST(test_ade, rejects_invalid_models_and_incompatible_states) {
  const auto grid = line();
  const Space space(grid, 1);
  const Field e{"E"}, p{"P"}, q{"Q"};
  const auto make = [&](ADE model) {
    Problem problem(EquationSystem({e}, {dt(e) == -dx(e)}));
    problem.add(grid.region("glass"), std::move(model));
    return DG(space, problem, {.flux = DG::rusanov([](const auto&) { return 1.; })});
  };
  EXPECT_THROW(make({{p}, {dt(p) == dx(e)}, {}}), std::invalid_argument);
  EXPECT_THROW(make({{p}, {dt(p) == q}, {}}), std::invalid_argument);
  EXPECT_THROW(make({{p}, {dt(p) == e}, {{e, -dt(e)}}}), std::invalid_argument);
  EXPECT_THROW(make({{p}, {dt(p) == e}, {{q, -p}}}), std::invalid_argument);
  EXPECT_THROW(make({{e}, {dt(e) == p}, {}}), std::invalid_argument);
  EXPECT_THROW(make({{p, q}, {dt(p) == q, dt(p) == e}, {}}), std::invalid_argument);
  EXPECT_THROW(make({{p}, {dt(p) == dt(q)}, {}}), std::invalid_argument);
  const auto solver = make(
      {.fields = {p}, .equations = {dt(p) == e}, .couplings = {{.target = e, .contribution = -p}}});
  auto state = solver.initial_state(e, [](double) { return 1.; });
  auto bad = state;
  bad.auxiliary[0].reshape({1, 4, 1});
  EXPECT_THROW(solver.rhs(bad), std::invalid_argument);
  EXPECT_THROW(scale_add_in_place(state, 1., bad, 1.), std::invalid_argument);
  EXPECT_EQ(state.groups[0](0, 0, 0), 1.);
  bad.auxiliary.clear();
  EXPECT_THROW(solver.rhs(bad), std::invalid_argument);
}
}  // namespace
}  // namespace oiseau::dg
