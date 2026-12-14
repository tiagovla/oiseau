// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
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
  EXPECT_THROW(DG::rusanov({}), std::invalid_argument);
  for (double speed : {-1.0, std::numeric_limits<double>::infinity()}) {
    const auto flux = DG::rusanov([speed](const auto&) { return speed; });
    EXPECT_THROW(flux(values, values, normal, values, values), std::invalid_argument);
  }
  const auto flux = DG::rusanov([](const auto&) { return 1.0; });
  EXPECT_THROW(flux(values, {}, normal, values, values), std::invalid_argument);
  EXPECT_THROW(flux(values, values, normal, {}, values), std::invalid_argument);
  EXPECT_THROW(flux(values, values, normal, values, {}), std::invalid_argument);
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
  const dg::solver::LinearDG1D::NumericalFlux flux =
      [&normals](std::span<const double> interior_trace, std::span<const double> exterior_trace,
                 const dg::solver::LinearDG1D::Normal& normal,
                 std::span<const double> interior_normal_flux,
                 std::span<const double> exterior_normal_flux) {
        normals.push_back(normal[0]);
        EXPECT_NEAR(interior_trace[0], 2.0, 1e-12);
        EXPECT_NEAR(interior_trace[1], 3.0, 1e-12);
        EXPECT_NEAR(exterior_trace[0], 3.0, 1e-12);
        EXPECT_NEAR(exterior_trace[1], 1.0, 1e-12);
        EXPECT_NEAR(interior_normal_flux[0], 3.0 * normal[0], 1e-12);
        EXPECT_NEAR(interior_normal_flux[1], 4.0 * normal[0], 1e-12);
        EXPECT_NEAR(exterior_normal_flux[0], normal[0], 1e-12);
        EXPECT_NEAR(exterior_normal_flux[1], 6.0 * normal[0], 1e-12);
        return std::vector<double>{interior_normal_flux[0] + 1.0, interior_normal_flux[1] - 2.0};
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
  const auto flux = [&](auto interior, auto exterior, const auto& normal, auto, auto, auto out) {
    if (interior[0] == 1.0) {
      const auto& values = state.groups.front();
      const auto* left = &values(0, 1, 0);
      const auto* right = &values(1, 0, 0);
      EXPECT_EQ(interior.data(), normal[0] > 0 ? left : right);
      EXPECT_EQ(exterior.data(), normal[0] > 0 ? right : left);
      ++shared_traces;
    }
    out[0] = normal[0] * interior[0];
  };
  const DG solver(mesh, {1, 1}, equations, DG::Policies{.flux_into = flux});
  state = solver.zero_state();
  state.groups[0](0, 1, 0) = state.groups[0](1, 0, 0) = 1.0;
  solver.rhs(state);
  EXPECT_EQ(shared_traces, 2u);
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
  const auto flux = [](auto interior, auto exterior, const auto&, auto physical, auto) {
    EXPECT_EQ(exterior[0], -interior[0]);
    return std::vector{physical[0]};
  };
  const DG solver(mesh, {1}, equations, flux, boundary, dg::solver::FaceIntegration::Nodal);
  const auto state = solver.initial_state(u, [](double x) { return x + 1.0; });
  const auto rhs = solver.rhs(state);
  for (const auto value : rhs.groups.front()) EXPECT_NEAR(value, -1.0, 1e-12);
}

TEST(test_linear_dg, rejects_flux_with_the_wrong_number_of_fields) {
  auto mesh = interval_mesh();
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  const auto empty_result = [](const auto&...) { return std::vector<double>{}; };
  const dg::solver::LinearDG1D bad_flux(mesh, {1}, equations,
                                        dg::solver::LinearDG1D::NumericalFlux(empty_result));

  EXPECT_THROW(bad_flux.rhs(bad_flux.zero_state()), std::invalid_argument);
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
  const dg::solver::LinearDG3D quadrature(mesh, space, equations, speed);
  const dg::solver::LinearDG3D nodal(mesh, space, equations, speed, {},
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
  const auto flux = [](auto, auto, const auto&, auto interior_flux, auto) {
    return std::vector{interior_flux[0] + 1.0};
  };
  const dg::solver::LinearDG1D quadrature(mesh, space, equations, flux);
  const dg::solver::LinearDG1D nodal(mesh, space, equations, flux, {},
                                     dg::solver::FaceIntegration::Nodal);
  const auto state = nodal.initial_state(u, [](double x) { return x * x; });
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
  const auto flux = [&](auto, auto, const auto&, auto physical, auto, auto output) {
    output[0] = physical[0];
    if (const auto* nested = std::exchange(active_solver, nullptr)) {
      const auto outer_flux = output[0];
      const auto inner = nested->rhs(nested->zero_state());
      for (const auto value : inner.groups.front()) EXPECT_EQ(value, 0.0);
      EXPECT_EQ(output[0], outer_flux);
    }
  };
  const DG solver(mesh, {1}, equations, DG::Policies{.flux_into = flux});
  const auto state = solver.initial_state(u, [](double x) { return x + 1.0; });
  active_solver = &solver;
  const auto outer = solver.rhs(state);
  EXPECT_EQ(active_solver, nullptr);
  for (const auto value : outer.groups.front()) EXPECT_NEAR(value, -1.0, 1e-12);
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
        mesh, space, equations, [](const auto&) { return 1.0; },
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

TEST(test_linear_dg, in_place_flux_matches_returned_flux_and_reuses_output) {
  auto mesh = interval_mesh();
  using DG = dg::solver::LinearDG1D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  DG::Policies policies{
      .numerical_flux = [](auto, auto, const auto&, auto interior_normal_flux, auto) {
        return std::vector<double>{interior_normal_flux[0] + 0.5};
      }};
  const DG returning(mesh, {1}, equations, policies);
  const auto state = returning.initial_state(u, [](double x) { return x; });
  const auto expected = returning.rhs(state);

  const double* buffer = nullptr;
  std::size_t face_calls = 0;
  policies.flux_into = [&](auto, auto, const auto&, auto interior_normal_flux, auto, auto output) {
    if (!buffer) buffer = output.data();
    EXPECT_EQ(output.data(), buffer);
    ASSERT_EQ(output.size(), 1u);
    output[0] = interior_normal_flux[0] + 0.5;
    ++face_calls;
  };
  EXPECT_THROW(DG(mesh, {1}, equations, policies), std::invalid_argument);
  policies.numerical_flux = {};
  const DG in_place(mesh, {1}, equations, policies);
  const auto actual = in_place.rhs(state);
  EXPECT_EQ(face_calls, 2u);
  for (std::size_t node = 0; node < 2; ++node) {
    EXPECT_DOUBLE_EQ(actual.groups[0](0, node, 0), expected.groups[0](0, node, 0));
  }
}

}  // namespace
}  // namespace oiseau
