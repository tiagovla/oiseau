// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/dg/tfsf.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/time/rk4.hpp"
#include "oiseau/time/run.hpp"
#include "oiseau/utils/integration.hpp"

namespace oiseau {
namespace {

mesh::Mesh interval_mesh() {
  return {mesh::Topology({{0, 1}}, {mesh::get_cell_type(mesh::CellKind::Interval)}),
          mesh::Geometry({0, 2}, 1)};
}

TEST(test_dg_state, arithmetic_validates_all_groups_before_writing) {
  using Array = xt::xarray<double>;
  using dg::solver::State;
  State target{{Array(Array::shape_type{1, 2, 2}, 2.), Array(Array::shape_type{1, 2, 2}, 3.)}};
  auto other = target;
  const auto reject = [&] {
    EXPECT_THROW(scale_add_in_place(target, 2., other, 1.), std::invalid_argument);
    EXPECT_THROW(add_scaled(target, other, 1.), std::invalid_argument);
    EXPECT_EQ(target.groups[0](0, 0, 0), 2.);
  };
  other.groups[1].reshape({2, 2});
  reject();
  other.groups[1].reshape({2, 1, 2});
  reject();
  other.groups[1] = Array(Array::storage_type(4, 0.), {1, 2, 2}, {0, 1, 2});
  reject();
  other.groups[1] = Array(Array::storage_type(2, 0.), {1, 2, 2}, {0, 2, 1});
  reject();
  other.groups.pop_back();
  reject();
  target.groups.emplace_back(Array::from_shape({0, 2, 2}));
  scale_add_in_place(target, 2., target, -0.5);
  EXPECT_EQ(target.groups[1](0, 1, 1), 4.5);
  EXPECT_EQ(add_scaled(target, target, -1.).groups[0](0, 0, 0), 0.);
  EXPECT_TRUE(add_scaled(State{}, State{}, 1.).groups.empty());
}

TEST(test_dg_state, visits_cell_views_in_group_order) {
  using Array = xt::xarray<double>;
  const dg::solver::State state{{Array(Array::shape_type{2, 2, 2}, 1.0),
                                 Array(Array::shape_type{0, 1, 2}, 2.0),
                                 Array(Array::shape_type{1, 3, 2}, 3.0)}};

  std::vector<std::pair<std::size_t, std::size_t>> visited;
  for (const auto& [group_index, row, values] : state.cells()) {
    ASSERT_LT(group_index, state.groups.size());
    const auto& group = state.groups[group_index];
    ASSERT_LT(row, group.shape()[0]);
    ASSERT_EQ(values.dimension(), 2);
    ASSERT_EQ(values.shape()[0], group.shape()[1]);
    ASSERT_EQ(values.shape()[1], group.shape()[2]);
    EXPECT_EQ(&values(1, 1), &group(row, 1, 1));
    visited.emplace_back(group_index, row);
  }
  EXPECT_EQ(visited, (std::vector<std::pair<std::size_t, std::size_t>>{{0, 0}, {0, 1}, {2, 0}}));
}

TEST(test_linear_dg, dielectric_interface_transmits_a_right_going_wave) {
  using DG = dg::solver::LinearDG1D;
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh mesh{mesh::Topology({{0, 1}, {1, 2}}, {interval, interval}),
                  mesh::Geometry({0, 1, 2}, 1)};
  mesh.add_region("glass", {1});
  const dg::Space space(mesh, 1);
  const dg::Field e{"E"}, h{"H"};
  const dg::Parameter eps{"epsilon"}, mu{"mu"};
  const dg::EquationSystem equations({e, h}, {mu * dt(h) == -dx(e), eps * dt(e) == -dx(h)});
  dg::Problem problem(equations);
  problem.material({{eps, 1.0}, {mu, 1.0}});
  problem.material(mesh.region("glass"), {{eps, 4.0}, {mu, 1.0}});

  const auto flux = [&](const DG::FaceSample& face, std::span<double> out) {
    const auto& m = face.interior_material();
    const auto& p = face.exterior_material();
    const double zm = std::sqrt(m[mu] / m[eps]);
    const double zp = std::sqrt(p[mu] / p[eps]);
    const double n = face.normal()[0];
    const auto a = face.interior_trace;
    const auto b = face.exterior_trace;
    out[0] = (n * (zm * a[1] + zp * b[1]) + a[0] - b[0]) / (zm + zp);
    out[1] = (n * (zp * a[0] + zm * b[0]) + zm * zp * (a[1] - b[1])) / (zm + zp);
    if (a[0] == b[0]) {
      EXPECT_DOUBLE_EQ(m[eps], p[eps]);
    } else {
      EXPECT_NEAR(n * out[1], 2.0 / 3.0, 1e-12);
      EXPECT_NEAR(n * out[0], 4.0 / 3.0, 1e-12);
    }
  };

  for (auto mode : {dg::solver::FaceIntegration::Nodal, dg::solver::FaceIntegration::Quadrature}) {
    const DG solver(space, problem, {.flux = flux, .face_integration = mode});
    auto state = solver.zero_state();
    xt::view(state.groups[0], 0, xt::all(), xt::all()).fill(1.0);
    auto workspace = solver.make_workspace();
    auto rhs = solver.zero_state();
    solver.rhs(state, rhs, workspace);
    solver.rhs(state, rhs, workspace);
    EXPECT_EQ(rhs.groups, solver.rhs(state).groups);
    // For linear elements the cell average is the mean of the endpoint values.
    const auto mean = [&](std::size_t cell, std::size_t field) {
      const auto& values = rhs.groups[0];
      return 0.5 * (values(cell, 0, field) + values(cell, 1, field));
    };
    EXPECT_NEAR(mean(0, 0), -1.0 / 3.0, 1e-12);
    EXPECT_NEAR(mean(0, 1), 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(mean(1, 0), 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(mean(1, 1), 2.0 / 3.0, 1e-12);
  }
}

TEST(test_linear_dg, problem_reuses_parameters_and_preserves_numeric_coefficients) {
  using DG = dg::solver::LinearDG1D;
  auto mesh = interval_mesh();
  const dg::Field u{"u"}, v{"v"}, w{"w"};
  const dg::Parameter a{"a"};
  dg::Problem problem(dg::EquationSystem(
      {u, v, w}, {a * dt(u) == -dx(u), a * dt(v) == dx(u), 2.0 * dt(w) == dx(u)}));
  problem.material({0}, {{a, 4.0}});
  int boundaries = 0;
  problem.boundary_state([&](auto, const auto&, auto) { ++boundaries; });
  const DG solver(mesh, {1}, problem, {.flux = DG::rusanov([](auto) { return 1.0; })});
  const auto rhs = solver.rhs(solver.initial_state(u, [](double x) { return x; }));
  EXPECT_EQ(boundaries, 2);
  for (std::size_t node = 0; node < 2; ++node) {
    EXPECT_NEAR(rhs.groups[0](0, node, 0), -0.25, 1e-12);
    EXPECT_NEAR(rhs.groups[0](0, node, 1), 0.25, 1e-12);
    EXPECT_NEAR(rhs.groups[0](0, node, 2), 0.5, 1e-12);
  }
}

TEST(test_linear_dg, problem_boundary_uses_the_solver_dimension) {
  const dg::Field u{"u"};
  dg::Problem problem(dg::EquationSystem({u}, {dt(u) == -dx(u)}));
  std::size_t dimension = 1;
  std::size_t calls = 0;
  problem.boundary_state([&](auto, std::span<const double> normal, auto) {
    EXPECT_EQ(normal.size(), dimension);
    ++calls;
  });
  const auto speed = [](const auto&) { return 1.0; };
  auto line = interval_mesh();
  using LineDG = dg::solver::LinearDG1D;
  const LineDG line_solver(line, {1}, problem, {.flux = LineDG::rusanov(speed)});
  line_solver.rhs(line_solver.zero_state());
  EXPECT_EQ(calls, 2u);

  dimension = 2;
  calls = 0;
  mesh::Mesh triangle{mesh::Topology({{0, 1, 2}}, {mesh::CellKind::Triangle}),
                      mesh::Geometry({{0, 0}, {1, 0}, {0, 1}})};
  using PlaneDG = dg::solver::LinearDG2D;
  const PlaneDG plane_solver(triangle, {1}, problem, {.flux = PlaneDG::rusanov(speed)});
  plane_solver.rhs(plane_solver.zero_state());
  EXPECT_GT(calls, 0u);
}

TEST(test_linear_dg, validates_problem_inputs) {
  using DG = dg::solver::LinearDG1D;
  auto mesh = interval_mesh();
  const dg::Field u{"u"};
  const dg::Parameter a{"a"};
  const dg::EquationSystem equations({u}, {a * dt(u) == -dx(u)});
  const dg::Material material{{a, 1.0}};
  DG::Policies policies{.flux = DG::rusanov([](auto) { return 1.0; })};
  EXPECT_THROW(a * dx(u), std::invalid_argument);
  EXPECT_THROW(dg::Material({{a, 0.0}}), std::invalid_argument);
  EXPECT_THROW(dg::Material({{a, 1.0}, {a, 2.0}}), std::invalid_argument);
  EXPECT_THROW(DG(mesh, {1}, equations, policies), std::invalid_argument);
  dg::Problem problem(equations);
  problem.material({{dg::Parameter{"a"}, 1.0}});
  EXPECT_THROW(DG(mesh, {1}, problem, policies), std::invalid_argument);
  problem.material(material);
  auto invalid = problem;
  invalid.material({1}, material);
  EXPECT_THROW(DG(mesh, {1}, invalid, policies), std::invalid_argument);
  problem.material({0}, material);
  problem.material({0}, material);
  EXPECT_THROW(DG(mesh, {1}, problem, policies), std::invalid_argument);

  dg::Problem valid(equations);
  valid.material(material);
  valid.boundary_state([](auto, auto, auto) {});
  policies.boundary_state = valid.boundary_state();
  EXPECT_THROW(DG(mesh, {1}, valid, policies), std::invalid_argument);
  policies.boundary_state = {};
  policies.flux = {};
  EXPECT_THROW(DG(mesh, {1}, valid, policies), std::invalid_argument);
}

static_assert(!std::is_constructible_v<dg::Space, mesh::Mesh&&, unsigned>);
static_assert(!std::is_constructible_v<dg::solver::LinearDG1D, dg::Space&&, dg::EquationSystem,
                                       dg::solver::LinearDG1D::Policies>);

TEST(test_linear_dg, borrows_the_space_and_checks_its_mesh_dimension) {
  const auto mesh = interval_mesh();
  const dg::Space space(mesh, 2);
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dt(u) == -dx(u)});
  const auto speed = [](const auto&) { return 1.0; };

  dg::solver::LinearDG1D original(space, equations, speed);
  const auto solver = std::move(original);
  EXPECT_EQ(&solver.space(), &space);
  EXPECT_EQ(&solver.space().mesh(), &mesh);
  EXPECT_THROW(dg::solver::LinearDG2D(space, equations, speed), std::invalid_argument);
}

TEST(test_linear_dg, validates_spatial_directions_and_flux_policy) {
  auto mesh = interval_mesh();
  const dg::Field u{"u"};
  const dg::EquationSystem unsupported({u}, {dg::dt(u) == -dg::dy(u)});
  const dg::EquationSystem zero_term({u}, {dg::dt(u) == -dg::dx(u) + 0.0 * dg::dy(u)});
  const auto speed = [](const auto&) { return 1.0; };

  EXPECT_THROW(dg::solver::LinearDG1D(mesh, {1}, unsupported, speed), std::invalid_argument);
  EXPECT_THROW(dg::solver::LinearDG2D(mesh, {1}, zero_term, speed), std::invalid_argument);
  EXPECT_THROW(
      dg::solver::LinearDG1D(mesh, {1}, zero_term, dg::solver::LinearDG1D::NumericalFlux{}),
      std::invalid_argument);
  EXPECT_NO_THROW(dg::solver::LinearDG1D(mesh, {1}, zero_term, speed));
}

TEST(test_linear_dg, rusanov_rejects_invalid_wave_speeds_and_mismatched_traces) {
  using DG = dg::solver::LinearDG1D;
  const DG::Normal normal{1.0};
  const std::vector<double> values{1.0};
  const dg::Material material{};
  std::vector<double> output(1);
  EXPECT_THROW(DG::rusanov({}), std::invalid_argument);
  for (double speed : {-1.0, std::numeric_limits<double>::infinity()}) {
    const auto flux = DG::rusanov([speed](const auto&) { return speed; });
    EXPECT_THROW(flux({values, values, normal, values, values, material, material}, output),
                 std::invalid_argument);
  }
  const auto flux = DG::rusanov([](const auto&) { return 1.0; });
  EXPECT_THROW(flux({values, {}, normal, values, values, material, material}, output),
               std::invalid_argument);
  EXPECT_THROW(flux({values, values, normal, {}, values, material, material}, output),
               std::invalid_argument);
  EXPECT_THROW(flux({values, values, normal, values, {}, material, material}, output),
               std::invalid_argument);
}

TEST(test_linear_dg, validates_state_shape_and_strides_before_sampling_or_computing_rhs) {
  auto mesh = interval_mesh();
  const dg::Field u{"u"}, v{"v"};
  const dg::EquationSystem equations({u, v}, {dg::dt(u) == -dg::dx(v), dg::dt(v) == -dg::dx(u)});
  const dg::solver::LinearDG1D solver(mesh, {1}, equations, [](const auto&) { return 1.0; });

  EXPECT_THROW(solver.rhs(dg::solver::State{}), std::invalid_argument);
  auto state = solver.zero_state();
  state.groups[0].reshape({2, 2});
  EXPECT_THROW(solver.rhs(state), std::invalid_argument);

  using Array = xt::xarray<double>;
  state.groups[0] = Array(Array::storage_type(4, 0.0), {1, 2, 2}, {0, 1, 2});
  EXPECT_THROW(solver.set_initial_condition(state, u, [](double x) { return x; }),
               std::invalid_argument);

  state = solver.initial_state(v, [](double x) { return x + 1.0; });
  EXPECT_THROW(solver.set_initial_condition(state, u, {}), std::invalid_argument);
  solver.set_initial_condition(state, u, [](double x) { return 2.0 * x; });
  EXPECT_NEAR(state.groups[0](0, 0, 0), 0.0, 1e-12);
  EXPECT_NEAR(state.groups[0](0, 1, 0), 4.0, 1e-12);
  EXPECT_NEAR(state.groups[0](0, 0, 1), 1.0, 1e-12);
  EXPECT_NEAR(state.groups[0](0, 1, 1), 3.0, 1e-12);
}

TEST(test_linear_dg, passes_both_normal_fluxes_to_the_policy_and_lifts_its_correction) {
  auto mesh = interval_mesh();
  const dg::Field u{"u"}, v{"v"};
  const dg::EquationSystem equations({u, v},
                                     {dg::dt(u) == -dg::dx(v), dg::dt(v) == -2.0 * dg::dx(u)});
  std::vector<double> normals;
  const dg::solver::LinearDG1D::NumericalFlux flux = [&normals](const auto& face, auto out) {
    normals.push_back(face.normal()[0]);
    EXPECT_NEAR(face.average(0), 2.5, 1e-12);
    EXPECT_NEAR(face.jump(1), -2.0, 1e-12);
    EXPECT_NEAR(face.average_flux(0), 2.0 * face.normal()[0], 1e-12);
    EXPECT_NEAR(face.interior(0), 2.0, 1e-12);
    EXPECT_NEAR(face.interior(1), 3.0, 1e-12);
    EXPECT_NEAR(face.exterior(0), 3.0, 1e-12);
    EXPECT_NEAR(face.exterior(1), 1.0, 1e-12);
    EXPECT_NEAR(face.interior_flux(0), 3.0 * face.normal()[0], 1e-12);
    EXPECT_NEAR(face.interior_flux(1), 4.0 * face.normal()[0], 1e-12);
    EXPECT_NEAR(face.exterior_flux(0), face.normal()[0], 1e-12);
    EXPECT_NEAR(face.exterior_flux(1), 6.0 * face.normal()[0], 1e-12);
    out[0] = face.interior_flux(0) + 1.0;
    out[1] = face.interior_flux(1) - 2.0;
  };
  const double* boundary_buffer = nullptr;
  const dg::solver::LinearDG1D solver(
      mesh, {1}, equations, flux,
      [&boundary_buffer](auto interior_trace, const auto&, auto exterior_trace) {
        if (!boundary_buffer) boundary_buffer = exterior_trace.data();
        EXPECT_EQ(exterior_trace.data(), boundary_buffer);
        EXPECT_DOUBLE_EQ(exterior_trace[0], interior_trace[0]);
        EXPECT_DOUBLE_EQ(exterior_trace[1], interior_trace[1]);
        exterior_trace[0] += 1.0;
        exterior_trace[1] -= 2.0;
      });
  auto state = solver.initial_state(u, [](double) { return 2.0; });
  solver.set_initial_condition(state, v, [](double) { return 3.0; });

  const auto rhs = solver.rhs(state);
  EXPECT_EQ(normals, (std::vector<double>{-1.0, 1.0}));
  for (std::size_t node = 0; node < 2; ++node) {
    EXPECT_NEAR(rhs.groups[0](0, node, 0), -1.0, 1e-12);
    EXPECT_NEAR(rhs.groups[0](0, node, 1), 2.0, 1e-12);
  }
}

TEST(test_linear_dg, nodal_flux_reads_both_traces_directly_from_the_state) {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh mesh{mesh::Topology({{0, 1}, {1, 2}}, {interval, interval}),
                  mesh::Geometry({0, 1, 2}, 1)};
  using DG = dg::solver::LinearDG1D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  DG::State state;
  std::size_t shared_traces = 0;
  const auto flux = [&](const DG::FaceSample& face, std::span<double> out) {
    if (face.interior(0) == 1.0) {
      const auto& values = state.groups.front();
      const auto* left = &values(0, 1, 0);
      const auto* right = &values(1, 0, 0);
      EXPECT_EQ(face.interior_trace.data(), face.normal()[0] > 0 ? left : right);
      EXPECT_EQ(face.exterior_trace.data(), face.normal()[0] > 0 ? right : left);
      ++shared_traces;
    }
    out[0] = face.normal()[0] * face.interior(0);
  };
  const DG solver(
      mesh, {1, 1}, equations,
      DG::Policies{.flux = flux, .face_integration = dg::solver::FaceIntegration::Nodal});
  state = solver.zero_state();
  state.groups[0](0, 1, 0) = state.groups[0](1, 0, 0) = 1.0;
  solver.rhs(state);
  EXPECT_EQ(shared_traces, 2u);
}

TEST(test_linear_dg, tfsf_validates_region_field_handles_and_background) {
  using Solver = dg::solver::LinearDG1D;
  const mesh::Mesh line{
      mesh::Topology({{0, 1}, {1, 2}, {2, 3}}, {mesh::CellKind::Interval, mesh::CellKind::Interval,
                                                mesh::CellKind::Interval}),
      mesh::Geometry({0, 1, 2, 3}, 1)};
  const dg::Space space(line, 1);
  const dg::Field u{"u"};
  const dg::Parameter eps{"epsilon"};
  const dg::EquationSystem equations({u}, {eps * dg::dt(u) == -dg::dx(u)});
  const Solver::Policies policies{.flux = Solver::rusanov([](auto) { return 1.; })};
  const dg::IncidentField incident{.fields = {u},
                                   .evaluate = [](double, auto, auto out) { out[0] = 1.; }};
  const mesh::Region total(1, "center", {1});
  dg::Problem background(equations);
  background.material({{eps, 1.}});
  const auto build = [&](const mesh::Region& region, const dg::IncidentField& field) {
    auto problem = background;
    problem.add(region, dg::TFSF{field});
    return Solver(space, problem, policies);
  };
  EXPECT_NO_THROW(build(total, incident));
  EXPECT_THROW(build({1, "empty", {}}, incident), std::invalid_argument);
  EXPECT_THROW(build({1, "outside", {3}}, incident), std::invalid_argument);
  EXPECT_THROW(build({1, "open", {0}}, incident), std::invalid_argument);
  EXPECT_THROW(build(total, {}), std::invalid_argument);
  EXPECT_THROW(build(total, {{dg::Field{"u"}}, incident.evaluate}), std::invalid_argument);
  EXPECT_THROW(build(total, {{u, u}, incident.evaluate}), std::invalid_argument);
  EXPECT_THROW(build(total, {{u}, incident.evaluate, 2}), std::invalid_argument);
  EXPECT_THROW(build(total, {{u}, incident.evaluate, 1, {2.}}), std::invalid_argument);
  background.material(total, {{eps, 2.}});
  EXPECT_THROW(build(total, incident), std::invalid_argument);
  background.add(total, dg::TFSF{incident});
  EXPECT_THROW(background.add(total, dg::TFSF{incident}), std::invalid_argument);
  EXPECT_NE(background.describe().find("TF/SF on center"), std::string::npos);
}

TEST(test_linear_dg, policies_default_to_quadrature_face_sampling) {
  using DG = dg::solver::LinearDG2D;
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2}}, {mesh::CellKind::Triangle}),
                  mesh::Geometry({{0, 0}, {1, 0}, {0, 1}})};
  const dg::Space space(mesh, 2);
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const auto flux = [](const DG::FaceSample& face, std::span<double> out) {
    out[0] = face.interior(0) * face.interior(0);
  };
  const DG policy_default(space, equations, DG::Policies{.flux = flux});
  const DG explicit_quadrature(
      space, equations,
      DG::Policies{.flux = flux, .face_integration = dg::solver::FaceIntegration::Quadrature});
  const DG convenience_default(space, equations, DG::NumericalFlux{flux});
  const DG nodal(space, equations, DG::NumericalFlux{flux}, {}, dg::solver::FaceIntegration::Nodal);
  const auto state = policy_default.initial_state(u, [](double x, double) { return x * x; });
  const auto expected = explicit_quadrature.rhs(state);
  const auto actual = policy_default.rhs(state);
  const auto convenience = convenience_default.rhs(state);
  const auto nodal_rhs = nodal.rhs(state);
  EXPECT_TRUE(xt::allclose(actual.groups[0], expected.groups[0], 0.0, 1e-12));
  EXPECT_TRUE(xt::allclose(actual.groups[0], convenience.groups[0], 0.0, 1e-12));
  EXPECT_FALSE(xt::allclose(actual.groups[0], nodal_rhs.groups[0], 0.0, 1e-10));
}

TEST(test_linear_dg, nodal_boundary_updates_only_the_exterior_trace) {
  auto mesh = interval_mesh();
  using DG = dg::solver::LinearDG1D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const auto boundary = [](auto interior, const auto&, auto exterior) {
    EXPECT_NE(interior.data(), exterior.data());
    EXPECT_EQ(interior[0], exterior[0]);
    exterior[0] *= -1.0;
  };
  const auto flux = [](const DG::FaceSample& face, std::span<double> out) {
    EXPECT_EQ(face.exterior(0), -face.interior(0));
    out[0] = face.interior_flux(0);
  };
  const DG solver(mesh, {1}, equations, flux, boundary, dg::solver::FaceIntegration::Nodal);
  const auto state = solver.initial_state(u, [](double x) { return x + 1.0; });
  const auto rhs = solver.rhs(state);
  for (const auto value : rhs.groups.front()) EXPECT_NEAR(value, -1.0, 1e-12);
}

TEST(test_linear_dg, rusanov_rejects_wrong_output_size) {
  using DG = dg::solver::LinearDG1D;
  const DG::Normal normal{1.0};
  const dg::Material material{};
  const std::vector<double> values{1.0};
  const DG::FaceSample face{values, values, normal, values, values, material, material};
  const auto flux = DG::rusanov([](auto) { return 1.0; });
  EXPECT_THROW(flux(face, {}), std::invalid_argument);
}

TEST(test_linear_dg, differentiates_a_linear_field_across_rotated_3d_cells) {
  const auto tetrahedron = mesh::get_cell_type(mesh::CellKind::Tetrahedron);
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2, 3}, {2, 0, 1, 4}}, {tetrahedron, tetrahedron}),
                  mesh::Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1}, 3)};
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u},
                                     {dg::dt(u) == -dg::dx(u) - 2.0 * dg::dy(u) - 3.0 * dg::dz(u)});
  const dg::solver::LinearDG3D solver(mesh, {1, 2}, equations, [](const auto&) { return 4.0; });
  const auto state =
      solver.initial_state(u, [](double x, double y, double z) { return x + 2.0 * y + 3.0 * z; });

  const auto rhs = solver.rhs(state);
  ASSERT_EQ(rhs.groups.size(), 2);
  for (const auto& group : rhs.groups) {
    for (const auto value : group) EXPECT_NEAR(value, -14.0, 1e-11);
  }
}

TEST(test_linear_dg, batches_coupled_fields_across_a_rotated_tetrahedral_interface) {
  const auto tetrahedron = mesh::get_cell_type(mesh::CellKind::Tetrahedron);
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2, 3}, {2, 0, 1, 4}}, {tetrahedron, tetrahedron}),
                  mesh::Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1}, 3)};
  const dg::Space space(mesh, 2);
  const dg::Field u{"u"}, v{"v"};
  const dg::EquationSystem equations({u, v}, {dg::dt(u) == -dg::dz(v), dg::dt(v) == -dg::dz(u)});
  const auto speed = [](const auto&) { return 1.0; };
  const dg::solver::LinearDG3D quadrature(space, equations, speed);
  const dg::solver::LinearDG3D nodal(space, equations, speed, {},
                                     dg::solver::FaceIntegration::Nodal);
  auto state = nodal.initial_state(u, [](double x, double y, double z) { return x + 2 * y + z; });
  nodal.set_initial_condition(state, v, [](double x, double, double z) { return x - 3 * z; });
  // A nonuniform jump makes the order of the shared face samples observable.
  xt::view(state.groups[0], 1, xt::all(), 0) *= 2.0;
  const auto expected = quadrature.rhs(state);
  const auto actual = nodal.rhs(state);
  for (std::size_t i = 0; i < actual.groups[0].size(); ++i) {
    EXPECT_NEAR(actual.groups[0].data()[i], expected.groups[0].data()[i], 1e-11);
  }
}

TEST(test_linear_dg, accumulates_nodal_and_quadrature_lifts_for_interleaved_orders) {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh mesh{mesh::Topology({{0, 1}, {1, 2}, {2, 3}}, {interval, interval, interval}),
                  mesh::Geometry({0, 1, 2, 3}, 1)};
  const dg::Space space(mesh, {1, 2, 1});
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const auto flux = [](const auto& face, auto out) { out[0] = face.interior_flux(0) + 1.0; };
  const dg::solver::LinearDG1D quadrature(space, equations, flux);
  const dg::solver::LinearDG1D nodal(space, equations, flux, {},
                                     dg::solver::FaceIntegration::Nodal);
  const auto state = nodal.initial_state(u, [](double x) { return x * x; });
  auto workspace = nodal.make_workspace();
  auto output = nodal.zero_state();
  EXPECT_THROW(nodal.rhs(output, output, workspace), std::invalid_argument);
  EXPECT_THROW(quadrature.rhs(state, output, workspace), std::invalid_argument);
  dg::solver::State empty;
  EXPECT_THROW(nodal.rhs(state, empty, workspace), std::invalid_argument);
  auto moved = std::move(workspace);
  EXPECT_THROW(nodal.rhs(state, output, workspace), std::invalid_argument);
  nodal.rhs(state, output, moved);
  EXPECT_EQ(output.groups, nodal.rhs(state).groups);
  const auto zero = nodal.zero_state();
  nodal.rhs(zero, output, moved);
  EXPECT_EQ(output.groups, nodal.rhs(zero).groups);

  auto reference = state;
  time::rk4_step(
      reference, 0., 0.01, [&](double, const auto& stage) { return nodal.rhs(stage); },
      dg::solver::add_scaled);
  auto advanced = state;
  time::RK4::step(nodal, advanced, 0., 0.01);
  EXPECT_EQ(advanced.groups, reference.groups);
  const auto expected = quadrature.rhs(state);
  const auto actual = nodal.rhs(state);
  for (std::size_t g = 0; g < actual.groups.size(); ++g) {
    for (std::size_t i = 0; i < actual.groups[g].size(); ++i) {
      EXPECT_NEAR(actual.groups[g].data()[i], expected.groups[g].data()[i], 1e-11);
    }
  }
}

TEST(test_linear_dg, nested_rhs_keeps_the_outer_flux_and_volume_buffers_intact) {
  auto mesh = interval_mesh();
  using DG = dg::solver::LinearDG1D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const DG* active_solver = nullptr;
  const auto flux = [&](const auto& face, auto output) {
    output[0] = face.interior_flux(0);
    if (const auto* nested = std::exchange(active_solver, nullptr)) {
      const auto outer_flux = output[0];
      const auto inner = nested->rhs(nested->zero_state());
      for (const auto value : inner.groups.front()) EXPECT_EQ(value, 0.0);
      EXPECT_EQ(output[0], outer_flux);
    }
  };
  const DG solver(mesh, {1}, equations, DG::Policies{.flux = flux});
  const auto state = solver.initial_state(u, [](double x) { return x + 1.0; });
  active_solver = &solver;
  const auto outer = solver.rhs(state);
  EXPECT_EQ(active_solver, nullptr);
  for (const auto value : outer.groups.front()) EXPECT_NEAR(value, -1.0, 1e-12);
}

TEST(test_linear_dg, internal_advection_flux_conserves_mass_and_dissipates_only_the_jump) {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh mesh{mesh::Topology({{0, 1}, {1, 2}}, {interval, interval}),
                  mesh::Geometry({0, 1, 2}, 1)};
  const dg::Space space(mesh, 1);
  const dg::Integration integration(space);
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dt(u) == -dx(u)});
  for (double speed : {0., 1.}) {
    const dg::solver::LinearDG1D solver(space, equations, [speed](const auto&) { return speed; });
    auto state = solver.zero_state();
    auto& values = state.groups.front();
    values(0, 1, 0) = 1.;
    values(1, 0, 0) = -1.;
    const auto derivative = solver.rhs(state);
    double mass_rate = 0.;
    double energy_rate = 0.;
    for (std::size_t cell = 0; cell < 2; ++cell) {
      const auto mass = integration.cell(cell).mass();
      for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
          const double residual = mass(i, j) * derivative.groups.front()(cell, j, 0);
          mass_rate += residual;
          energy_rate += values(cell, i, 0) * residual;
        }
      }
    }
    // Zero endpoint traces leave only -speed * jump^2 / 2 at the internal face.
    EXPECT_NEAR(mass_rate, 0., 1e-13);
    EXPECT_NEAR(energy_rate, -2. * speed, 1e-13);
  }
}

TEST(test_linear_dg, increasing_order_resolves_the_derivative_of_a_smooth_field) {
  auto mesh = interval_mesh();
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dt(u) == -dx(u)});
  double previous = 1.;
  for (unsigned order : {2u, 4u, 6u, 8u}) {
    const dg::solver::LinearDG1D solver(mesh, {order}, equations, [](const auto&) { return 1.; });
    const auto state = solver.initial_state(u, [](double x) { return std::sin(x); });
    const auto derivative = solver.rhs(state);
    const auto& nodes = solver.space().element_groups().front().nodes;
    double error = 0.;
    for (std::size_t i = 0; i <= order; ++i) {
      error =
          std::max(error, std::abs(derivative.groups.front()(0, i, 0) + std::cos(nodes(0, i, 0))));
    }
    EXPECT_LT(error, previous);
    previous = error;
  }
  EXPECT_LT(previous, 1e-6);
}

TEST(test_linear_dg, differentiates_affine_fields_on_skew_and_thin_triangles) {
  std::mt19937 generator(175);
  std::uniform_real_distribution<double> shift(-1., 1.);
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dt(u) == -dy(u)});
  for (double height : {1., 0.1, 0.001, 0.00001}) {
    const double x = shift(generator);
    const double y = shift(generator);
    mesh::Mesh mesh{mesh::Topology({{0, 1, 2}}, {mesh::get_cell_type(mesh::CellKind::Triangle)}),
                    mesh::Geometry({x, y, x + 1., y, x + shift(generator), y + height}, 2)};
    const dg::solver::LinearDG2D solver(mesh, {2}, equations, [](const auto&) { return 1.; });
    const auto state = solver.initial_state(u, [](double x, double y) { return x + 2. * y; });
    const auto derivative = solver.rhs(state);
    // Mapping to the physical y derivative amplifies roundoff by the inverse height.
    const double tolerance = 256. * std::numeric_limits<double>::epsilon() / height;
    for (double value : derivative.groups.front()) EXPECT_NEAR(value, -2., tolerance);
  }
}

TEST(test_linear_dg, quadratic_advection_converges_at_third_order_in_space) {
  constexpr unsigned order = 2;
  constexpr double final_time = 0.125;
  constexpr std::size_t steps = 256;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const auto pulse = [](double x) {
    // The smooth pulse stays inside [0, 1], so the exact inflow is zero.
    const double scaled = (x - 0.375) / 0.25;
    if (std::abs(scaled) >= 1.0) return 0.0;
    return std::exp(1.0 - 1.0 / (1.0 - scaled * scaled));
  };

  const auto [points, weights] = utils::integration::quadrature(15);
  const auto reference = dg::nodal::get_ref_element(dg::nodal::RefElementType::Line, order);
  const auto interpolation = xt::linalg::dot(reference->vandermonde(points), reference->inv_v());
  const auto l2_error = [&](std::size_t cell_count) {
    const double h = 1.0 / static_cast<double>(cell_count);
    std::vector<double> vertices(cell_count + 1);
    std::vector<std::vector<std::size_t>> cells(cell_count);
    for (std::size_t i = 0; i < cell_count; ++i) {
      vertices[i] = static_cast<double>(i) * h;
      cells[i] = {i, i + 1};
    }
    vertices.back() = 1.0;
    const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
    mesh::Mesh mesh{
        mesh::Topology(std::move(cells), std::vector<mesh::CellType>(cell_count, interval)),
        mesh::Geometry(std::move(vertices), 1)};
    const dg::Space space(mesh, order);
    const dg::solver::LinearDG1D solver(
        space, equations, [](const auto&) { return 1.0; },
        [](const auto&, const auto&, auto exterior_trace) { exterior_trace[0] = 0.0; });
    auto state = solver.initial_state(u, pulse);
    time::RK4 rk4;
    time::run(rk4, solver, state, 0.0, final_time / steps, steps);

    const auto groups = space.element_groups();
    const auto& cell_indices = groups.front().cell_indices;
    const auto& values = state.groups.front();
    double squared_error = 0.0;
    for (std::size_t cell = 0; cell < cell_count; ++cell) {
      const double left = static_cast<double>(cell_indices[cell]) * h;
      const auto interpolated =
          xt::linalg::dot(interpolation, xt::view(values, cell, xt::all(), 0));
      for (std::size_t q = 0; q < weights.size(); ++q) {
        const double x = left + 0.5 * h * (1.0 + points(q));
        const double error = interpolated(q) - pulse(x - final_time);
        squared_error += 0.5 * h * weights(q) * error * error;
      }
    }
    return std::sqrt(squared_error);
  };

  // Use the same small RK4 step on every mesh to keep time error below spatial error.
  double coarse_error = l2_error(32);
  for (const std::size_t cell_count : {64, 128}) {
    const double fine_error = l2_error(cell_count);
    ASSERT_TRUE(std::isfinite(fine_error));
    ASSERT_GT(fine_error, 0.0);
    EXPECT_GE(std::log2(coarse_error / fine_error), 2.75)
        << "at " << cell_count << " cells, L2 error " << coarse_error << " -> " << fine_error;
    coarse_error = fine_error;
  }
}

TEST(test_linear_dg, numerical_flux_reuses_output) {
  auto mesh = interval_mesh();
  using DG = dg::solver::LinearDG1D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const double* buffer = nullptr;
  std::size_t face_calls = 0;
  const auto flux = [&](const DG::FaceSample& face, std::span<double> output) {
    if (!buffer) buffer = output.data();
    EXPECT_EQ(output.data(), buffer);
    ASSERT_EQ(output.size(), 1u);
    output[0] = face.interior_flux(0) + 0.5;
    ++face_calls;
  };
  const DG solver(mesh, {1}, equations, DG::Policies{.flux = flux});
  const auto state = solver.initial_state(u, [](double x) { return x; });
  const auto actual = solver.rhs(state);
  EXPECT_EQ(face_calls, 2u);
  for (std::size_t node = 0; node < 2; ++node) {
    EXPECT_NEAR(actual.groups[0](0, node, 0), -1.5, 1e-12);
  }
}

}  // namespace
}  // namespace oiseau
