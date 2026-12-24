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
#include <numeric>
#include <ranges>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/core/xmath.hpp>
#include <xtensor/core/xoperation.hpp>
#include <xtensor/generators/xbuilder.hpp>
#include <xtensor/misc/xmanipulation.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/integration/quadrature.hpp"
#include "oiseau/dg/quadrature_rule.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau {
namespace {

static_assert(std::is_same_v<dg::QuadratureRule, dg::Integration::QuadratureRule>);

TEST(DGFaceQuadratureTest, point_has_one_weight_and_no_coordinates) {
  const auto [nodes, weights] = dg::detail::make_face_quadrature(mesh::CellKind::Point, 2);
  ASSERT_EQ(nodes.dimension(), 2);
  EXPECT_EQ(nodes.shape()[0], 1);
  EXPECT_EQ(nodes.shape()[1], 0);
  ASSERT_EQ(weights.size(), 1);
  EXPECT_DOUBLE_EQ(weights(0), 1.0);
}

TEST(DGFaceQuadratureTest, line_integrates_fourth_degree_moment) {
  const auto [nodes, weights] = dg::detail::make_face_quadrature(mesh::CellKind::Interval, 2);
  ASSERT_EQ(nodes.dimension(), 1);
  ASSERT_EQ(nodes.size(), weights.size());
  EXPECT_NEAR(xt::sum(weights)(), 2.0, 1e-12);
  EXPECT_NEAR(xt::sum(xt::pow(nodes, 4) * weights)(), 2.0 / 5.0, 1e-12);
}

TEST(DGFaceQuadratureTest, triangle_integrates_mixed_fifth_degree_moment) {
  const auto [nodes, weights] = dg::detail::make_face_quadrature(mesh::CellKind::Triangle, 2);
  ASSERT_EQ(nodes.dimension(), 2);
  ASSERT_EQ(nodes.shape()[0], weights.size());
  ASSERT_EQ(nodes.shape()[1], 2);
  const auto r = xt::col(nodes, 0);
  const auto s = xt::col(nodes, 1);
  EXPECT_NEAR(xt::sum(weights)(), 2.0, 1e-12);
  // Integrate r^3 s^2 over -1 <= r <= 1 and -1 <= s <= -r.
  EXPECT_NEAR(xt::sum(xt::pow(r, 3) * xt::pow(s, 2) * weights)(), -2.0 / 21.0, 1e-12);
}

TEST(DGFaceQuadratureTest, square_integrates_tensor_product_moment) {
  const auto [nodes, weights] = dg::detail::make_face_quadrature(mesh::CellKind::Quadrilateral, 2);
  ASSERT_EQ(nodes.dimension(), 2);
  ASSERT_EQ(nodes.shape()[0], weights.size());
  ASSERT_EQ(nodes.shape()[1], 2);
  const auto r = xt::col(nodes, 0);
  const auto s = xt::col(nodes, 1);
  EXPECT_NEAR(xt::sum(weights)(), 4.0, 1e-12);
  EXPECT_NEAR(xt::sum(xt::pow(r, 4) * xt::pow(s, 4) * weights)(), 4.0 / 25.0, 1e-12);
}

TEST(DGFaceQuadratureTest, rejects_invalid_shape_and_order) {
  EXPECT_THROW(dg::detail::make_face_quadrature(mesh::CellKind::Tetrahedron, 2), std::logic_error);
  const auto oversized_order = std::numeric_limits<unsigned>::max();
  EXPECT_THROW(dg::detail::make_face_quadrature(mesh::CellKind::Interval, oversized_order),
               std::invalid_argument);
}

TEST(DGFaceQuadratureTest, corner_weights_map_a_point_on_an_oriented_edge) {
  const std::array cell_vertices = {std::array{-1.0, -1.0, 0.0}, std::array{1.0, -1.0, 0.0},
                                    std::array{-1.0, 1.0, 0.0}};
  const std::array face_vertices{1, 2};
  const dg::Integration::QuadratureRule quadrature{.nodes = {0.5}, .weights = {1.0}};

  EXPECT_EQ(dg::detail::corner_weights(face_vertices.size(), quadrature.nodes, 0),
            (std::array{0.25, 0.75, 0.0, 0.0}));
  const auto points =
      dg::detail::face_points(cell_vertices, face_vertices, 2, {0, 1, 2, 3}, quadrature.nodes);
  const auto reversed =
      dg::detail::face_points(cell_vertices, face_vertices, 2, {1, 0, 2, 3}, quadrature.nodes);
  EXPECT_EQ(points, (dg::Integration::Matrix{{-0.5, 0.5}}));
  EXPECT_EQ(reversed, (dg::Integration::Matrix{{0.5, -0.5}}));
}

// One quadrilateral and two triangles, followed by a boundary edge.
// Apply a shear and translation so the physical Jacobian is not diagonal.
//
// 3-------2-------5
// |       | \     |
// |       |   \   |
// |       |     \ |
// 0-------1-------4
//
// Vertex orders are (0, 1, 2, 3), (1, 4, 2), and (4, 5, 2).
//
// Cell winding for reversed=true
//
// 3-------2-------5
// |       | \ CCW |
// |  CW   |   \   |
// |       | CW  \ |
// 0-------1-------4
//
// Vertex orders are (3, 2, 1, 0), (2, 4, 1), and (4, 5, 2).

mesh::Mesh mixed_mesh(bool reversed) {
  std::vector<std::vector<std::size_t>> cells = {{0, 1, 2, 3}, {1, 4, 2}, {4, 5, 2}, {0, 1}};
  if (reversed) {
    // Leave the second triangle positive to exercise both face permutations.
    std::ranges::reverse(cells[0]);
    std::ranges::reverse(cells[1]);
  }
  const auto quad = mesh::get_cell_type(mesh::CellKind::Quadrilateral);
  const auto triangle = mesh::get_cell_type(mesh::CellKind::Triangle);
  std::vector<double> coordinates;
  // Affine transformation: x' = 1 + 2x + 0.5y, y' = -2 + 0.25x + 1.5y.
  for (const auto& point :
       std::array<std::array<double, 2>, 6>{{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {2, 0}, {2, 1}}}) {
    coordinates.push_back(1.0 + 2.0 * point[0] + 0.5 * point[1]);
    coordinates.push_back(-2.0 + 0.25 * point[0] + 1.5 * point[1]);
  }
  return {mesh::Topology(std::move(cells),
                         {quad, triangle, triangle, mesh::get_cell_type(mesh::CellKind::Interval)}),
          mesh::Geometry(std::move(coordinates), 2)};
}

class DGIntegrationTest : public ::testing::TestWithParam<bool> {};

TEST_P(DGIntegrationTest, mass_and_stiffness_satisfy_physical_integral_identities) {
  bool reversed = GetParam();
  auto mesh = mixed_mesh(reversed);
  const dg::Space space(mesh, {2, 3, 4});
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Integration integration(mesh, space, connectivity, geometry);

  constexpr double tolerance = 1e-11;
  const auto expect_matrix_near = [](const char* name, const dg::Integration::Matrix& actual,
                                     const dg::Integration::Matrix& expected) {
    SCOPED_TRACE(name);
    ASSERT_EQ(actual.shape(), expected.shape());
    for (const auto& index : xt::argwhere(!xt::isclose(actual, expected, 0.0, tolerance))) {
      const auto i = index[0];
      const auto j = index[1];
      EXPECT_NEAR(actual(i, j), expected(i, j), tolerance) << "entry (" << i << ", " << j << ")";
    }
  };

  ASSERT_EQ(integration.cells().size(), 4);
  for (const auto [cell_index, cell] : std::views::enumerate(integration.cells())) {
    SCOPED_TRACE(cell_index);
    ASSERT_EQ(cell.has_group(), cell_index != 3);
    if (!cell.has_group()) {
      EXPECT_TRUE(cell.face_rules().empty());
      continue;
    }
    const auto mass = cell.mass();
    const auto inverse_mass = cell.inverse_mass();
    const auto stiffness_x = cell.stiffness_x();
    const auto stiffness_y = cell.stiffness_y();
    const auto nodes = cell.node_count();
    const auto area = cell_index == 0 ? 2.875 : 1.4375;
    EXPECT_NEAR(xt::sum(mass)(), area, tolerance);
    expect_matrix_near("mass times inverse mass", xt::linalg::dot(mass, inverse_mass),
                       xt::eye<double>(nodes));

    dg::Integration::Matrix boundary_x = xt::zeros<double>({nodes, nodes});
    dg::Integration::Matrix boundary_y = xt::zeros<double>({nodes, nodes});
    for (const auto& face : cell.face_rules()) {
      const auto& trace = face.interior->trace;
      auto weights = xt::empty<double>({face.point_count()});
      for (std::size_t q = 0; q < face.point_count(); ++q) {
        weights(q) = face.physical_weight(q);
      }
      const auto weighted_trace = xt::view(weights, xt::all(), xt::newaxis()) * trace;
      const auto face_mass = xt::linalg::dot(xt::transpose(trace), weighted_trace);
      boundary_x += face.normal(0)[0] * face_mass;
      boundary_y += face.normal(0)[1] * face_mass;
    }
    expect_matrix_near("x stiffness", stiffness_x + xt::transpose(stiffness_x), boundary_x);
    expect_matrix_near("y stiffness", stiffness_y + xt::transpose(stiffness_y), boundary_y);
  }
}

TEST_P(DGIntegrationTest, unequal_orders_trace_the_same_polynomial_at_shared_face_points) {
  bool reversed = GetParam();
  auto mesh = mixed_mesh(reversed);
  const dg::Space space(mesh, {2, 3, 4});
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Integration integration(mesh, space, connectivity, geometry);
  const auto groups = space.element_groups();
  std::size_t interior_sides = 0;
  for (std::size_t cell_index = 0; cell_index < 3; ++cell_index) {
    const auto& cell = integration.cell(cell_index);
    for (const auto& face : cell.face_rules()) {
      if (face.is_boundary()) continue;
      ++interior_sides;
      EXPECT_FALSE(face.interior_nodal);
      EXPECT_FALSE(face.exterior_nodal);
      const auto& neighbor = integration.cell(face.neighbor_cell);
      const auto& interior_nodes = groups[cell.group_index].nodes;
      const auto& exterior_nodes = groups[neighbor.group_index].nodes;
      ASSERT_EQ(face.interior->trace.shape()[0], face.exterior->trace.shape()[0]);
      for (std::size_t q = 0; q < face.point_count(); ++q) {
        // Constants, both coordinates, and a quadratic distinguish alignment errors.
        for (int polynomial = 0; polynomial < 4; ++polynomial) {
          const auto value = [polynomial](double x, double y) {
            if (polynomial == 0) return 1.0;
            if (polynomial == 1) return x;
            if (polynomial == 2) return y;
            return x * x + x * y + y * y;
          };
          double interior_trace = 0.0, exterior_trace = 0.0;
          for (std::size_t i = 0; i < interior_nodes.shape()[1]; ++i) {
            interior_trace +=
                face.interior->trace(q, i) * value(interior_nodes(cell.group_cell_index, i, 0),
                                                   interior_nodes(cell.group_cell_index, i, 1));
          }
          for (std::size_t i = 0; i < exterior_nodes.shape()[1]; ++i) {
            exterior_trace +=
                face.exterior->trace(q, i) * value(exterior_nodes(neighbor.group_cell_index, i, 0),
                                                   exterior_nodes(neighbor.group_cell_index, i, 1));
          }
          EXPECT_NEAR(interior_trace, exterior_trace, 1e-11);
        }
      }
    }
  }
  EXPECT_EQ(interior_sides, 4);
}

TEST_P(DGIntegrationTest, nodal_face_flux_matches_quadrature_for_discontinuous_state) {
  auto mesh = mixed_mesh(GetParam());
  const dg::Space space(mesh, 3);
  const dg::Integration integration(space);
  for (const auto& cell : integration.cells()) {
    for (const auto& face : cell.face_rules()) {
      const bool matches = face.is_boundary() ||
                           integration.cell(face.neighbor_cell).group_index == cell.group_index;
      ASSERT_EQ(bool(face.interior_nodal), matches);
      EXPECT_EQ(bool(face.exterior_nodal), matches && !face.is_boundary());
      if (matches) EXPECT_EQ(face.interior_nodal->nodes.size(), 4);
    }
  }

  using dg::solver::LinearDG2D;
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u) + 2.0 * dg::dy(u)});
  const auto flux = [](const LinearDG2D::FaceSample& face, std::span<double> out) {
    out[0] = face.average_flux(0);
  };
  std::vector<double> boundary_traces;
  const auto boundary = [&](auto interior_trace, const auto&, auto exterior_trace) {
    boundary_traces.push_back(interior_trace[0]);
    exterior_trace[0] = -interior_trace[0];
  };
  const LinearDG2D quadrature(space, equations, flux, boundary);
  const LinearDG2D nodal(
      space, equations,
      LinearDG2D::Policies{.flux = flux,
                           .boundary_state = boundary,
                           .face_integration = dg::solver::FaceIntegration::Nodal});
  auto state = nodal.initial_state(u, [](double x, double y) { return x * x + y; });
  const auto& cell = integration.cell(1);
  state.groups[cell.group_index](cell.group_cell_index, 0, 0) += 3.0;

  const auto expected = quadrature.rhs(state);
  const auto quadrature_traces = boundary_traces;
  boundary_traces.clear();
  const auto actual = nodal.rhs(state);
  std::vector<double> nodal_traces;
  for (const auto& cell : integration.cells()) {
    for (const auto& face : cell.face_rules()) {
      if (!face.is_boundary()) continue;
      for (const auto node : face.interior_nodal->nodes) {
        nodal_traces.push_back(state.groups[cell.group_index](cell.group_cell_index, node, 0));
      }
    }
  }
  EXPECT_NE(quadrature_traces, nodal_traces);
  EXPECT_EQ(boundary_traces, nodal_traces);
  for (auto mode : {dg::solver::FaceIntegration::Quadrature, dg::solver::FaceIntegration::Nodal}) {
    boundary_traces.clear();
    const LinearDG2D explicit_solver(space, equations, flux, boundary, mode);
    explicit_solver.rhs(state);
    EXPECT_EQ(boundary_traces,
              mode == dg::solver::FaceIntegration::Nodal ? nodal_traces : quadrature_traces);
  }
  for (std::size_t group = 0; group < actual.groups.size(); ++group) {
    for (std::size_t i = 0; i < actual.groups[group].size(); ++i) {
      EXPECT_NEAR(actual.groups[group].data()[i], expected.groups[group].data()[i], 1e-10);
    }
  }
}

TEST_P(DGIntegrationTest, linear_solver_preserves_constants_and_differentiates_quadratics) {
  bool reversed = GetParam();
  auto mesh = mixed_mesh(reversed);
  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u) - 0.5 * dg::dy(u)});
  const dg::solver::LinearDG2D solver(mesh, {2, 3, 4}, equations, [](const auto& normal) {
    return std::abs(normal[0] + 0.5 * normal[1]);
  });
  for (const bool constant : {true, false}) {
    SCOPED_TRACE(constant);
    const auto state = solver.initial_state(
        u, [constant](double x, double y) { return constant ? 3.0 : x * x + x * y + y * y; });
    const auto rhs = solver.rhs(state);
    const auto groups = solver.space().element_groups();
    for (std::size_t g = 0; g < groups.size(); ++g) {
      const auto& nodes = groups[g].nodes;
      for (std::size_t cell = 0; cell < nodes.shape()[0]; ++cell) {
        for (std::size_t node = 0; node < nodes.shape()[1]; ++node) {
          const auto x = nodes(cell, node, 0), y = nodes(cell, node, 1);
          EXPECT_NEAR(rhs.groups[g](cell, node, 0), constant ? 0.0 : -2.5 * x - 2.0 * y, 1e-10);
        }
      }
    }
  }
}

TEST_P(DGIntegrationTest, reference_operators_are_shared_and_own_their_lifetime) {
  const auto integration = [] {
    bool reversed = GetParam();
    auto mesh = mixed_mesh(reversed);
    const dg::Space space(mesh, 3);
    return dg::Integration(space);
  }();
  const auto copy = integration;
  EXPECT_EQ(integration.cell(1).reference, integration.cell(2).reference);
  EXPECT_NE(integration.cell(0).reference, integration.cell(1).reference);
  EXPECT_EQ(copy.cell(1).reference, integration.cell(1).reference);
  EXPECT_EQ(copy.cell(1).face_rules()[0].interior, integration.cell(1).face_rules()[0].interior);
  EXPECT_EQ(copy.cell(1).face_rules()[0].point_count(), 4);
  const auto mass = copy.cell(1).mass();
  EXPECT_NEAR(std::accumulate(mass.begin(), mass.end(), 0.0), 1.4375, 1e-11);
}

TEST_P(DGIntegrationTest, face_rules_share_reference_data_and_apply_cell_scaling) {
  bool reversed = GetParam();
  auto mesh = mixed_mesh(reversed);
  const dg::Space space(mesh, 3);
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Integration integration(mesh, space, connectivity, geometry);
  const auto quadrature = integration.cell(0).face_rules()[0].interior->quadrature;
  for (std::size_t face = 0; face < 3; ++face) {
    EXPECT_EQ(integration.cell(1).face_rules()[face].interior,
              integration.cell(2).face_rules()[face].interior);
  }
  bool forward = false;
  reversed = false;
  for (std::size_t cell_index = 0; cell_index < 3; ++cell_index) {
    const auto& cell = integration.cell(cell_index);
    const auto inverse_mass = cell.inverse_mass();
    for (std::size_t f = 0; f < cell.face_rules().size(); ++f) {
      const auto& face = cell.face_rules()[f];
      EXPECT_EQ(face.interior->quadrature, quadrature);
      EXPECT_EQ(face.point_count(), 4);
      double measure = 0.0;
      for (std::size_t q = 0; q < face.point_count(); ++q) {
        EXPECT_GT(face.physical_weight(q), 0.0);
        measure += face.physical_weight(q);
        for (std::size_t i = 0; i < cell.node_count(); ++i) {
          double lift = 0.0;
          for (std::size_t j = 0; j < cell.node_count(); ++j) {
            lift += inverse_mass(i, j) * face.interior->trace(q, j) * face.physical_weight(q);
          }
          EXPECT_NEAR(face.physical_lift(q, i), lift, 1e-11);
        }
      }
      EXPECT_NEAR(measure, geometry.cell(cell_index).faces()[f].measure, 1e-12);
      if (face.is_boundary()) {
        EXPECT_EQ(face.exterior, nullptr);
        continue;
      }
      EXPECT_EQ(face.exterior->quadrature, quadrature);
      const auto& connection = connectivity.faces(cell_index)[f];
      ASSERT_TRUE(connection.exact);
      const auto& opposite =
          integration.cell(face.neighbor_cell).face_rules()[connection.exact->neighbor_face];
      if (connection.exact->vertex_permutation[0] == 0) {
        forward = true;
        EXPECT_EQ(face.exterior, opposite.interior);
      } else {
        reversed = true;
        EXPECT_NE(face.exterior, opposite.interior);
        for (std::size_t q = 0; q < face.point_count(); ++q) {
          for (std::size_t node = 0; node < face.exterior->trace.shape()[1]; ++node) {
            EXPECT_NEAR(face.exterior->trace(q, node),
                        opposite.interior->trace(face.point_count() - 1 - q, node), 1e-12);
          }
        }
      }
    }
  }
  EXPECT_TRUE(forward);
  EXPECT_EQ(reversed, GetParam());
}

TEST(DGIntegrationInputTest, rejects_inputs_from_different_meshes) {
  auto mesh = mixed_mesh(false);
  auto other_mesh = mesh;
  const dg::Space space(mesh, 1);
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Space other_space(other_mesh, 1);
  const dg::Connectivity other_connectivity(other_mesh);
  const dg::Geometry other_geometry(other_mesh);

  EXPECT_THROW(dg::Integration(mesh, other_space, connectivity, geometry), std::invalid_argument);
  EXPECT_THROW(dg::Integration(mesh, space, other_connectivity, geometry), std::invalid_argument);
  EXPECT_THROW(dg::Integration(mesh, space, connectivity, other_geometry), std::invalid_argument);
}

TEST(DGIntegrationDimensionTest, interval_has_only_x_volume_operators) {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  mesh::Mesh mesh{mesh::Topology({{0, 1}}, {interval}), mesh::Geometry({0.0, 2.0}, 1)};
  const dg::Space space(mesh, 1);
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Integration integration(mesh, space, connectivity, geometry);
  const auto& cell = integration.cell(0);

  EXPECT_EQ(cell.weak_derivative_x.size(), 4);
  EXPECT_TRUE(cell.weak_derivative_y.empty());
  EXPECT_TRUE(cell.weak_derivative_z.empty());
  EXPECT_EQ(cell.stiffness_y().dimension(), 0);
  EXPECT_EQ(cell.stiffness_z().dimension(), 0);
  ASSERT_EQ(cell.face_rules().size(), 2);
  EXPECT_EQ(cell.face_rules()[0].interior->quadrature, cell.face_rules()[1].interior->quadrature);
  for (const auto [endpoint, face] : std::views::enumerate(cell.face_rules())) {
    ASSERT_TRUE(face.interior_nodal);
    EXPECT_EQ(face.interior_nodal->nodes,
              (std::vector<std::size_t>{static_cast<std::size_t>(endpoint)}));
    EXPECT_FALSE(face.exterior_nodal);
  }
}

TEST(DGIntegrationDimensionTest, rotated_tetrahedral_interface_shares_both_oriented_rules) {
  const auto tetrahedron = mesh::get_cell_type(mesh::CellKind::Tetrahedron);
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2, 3}, {2, 0, 1, 4}}, {tetrahedron, tetrahedron}),
                  mesh::Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1}, 3)};
  const dg::Space space(mesh, {1, 2});
  const dg::Connectivity connectivity(mesh);
  const dg::Geometry geometry(mesh);
  const dg::Integration integration(mesh, space, connectivity, geometry);

  constexpr std::size_t shared_face = 3;
  const auto& connection = connectivity.faces(0)[shared_face];
  ASSERT_TRUE(connection.exact);
  ASSERT_EQ(connection.exact->neighbor_cell, 1);
  ASSERT_EQ(connection.exact->neighbor_face, shared_face);
  EXPECT_EQ(connection.exact->vertex_permutation, (std::vector<std::size_t>{1, 2, 0}));

  const auto& cell = integration.cell(0);
  const auto& first = cell.face_rules()[shared_face];
  const auto& second = integration.cell(1).face_rules()[shared_face];
  ASSERT_TRUE(first.exterior);
  ASSERT_TRUE(second.exterior);
  EXPECT_EQ(first.interior, second.exterior);
  EXPECT_EQ(first.exterior, second.interior);
  EXPECT_EQ(first.interior->quadrature, first.exterior->quadrature);

  const auto weak_z = xt::linalg::dot(cell.inverse_mass(), cell.stiffness_z());
  ASSERT_EQ(cell.weak_derivative_z.size(), weak_z.size());
  for (const auto [i, expected] : std::views::enumerate(weak_z)) {
    EXPECT_NEAR(cell.weak_derivative_z[i], expected, 1e-12);
  }
}

TEST(DGIntegrationDimensionTest, rotated_tetrahedral_interface_aligns_high_order_face_nodes) {
  const auto tetrahedron = mesh::get_cell_type(mesh::CellKind::Tetrahedron);
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2, 3}, {2, 0, 1, 4}}, {tetrahedron, tetrahedron}),
                  mesh::Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1}, 3)};
  const dg::Space space(mesh, 5);
  const dg::Integration integration(space);
  const auto& nodes = space.element_groups().front().nodes;
  const auto& first = integration.cell(0).face_rules()[3];
  const auto& second = integration.cell(1).face_rules()[3];
  ASSERT_TRUE(first.interior_nodal);
  ASSERT_TRUE(first.exterior_nodal);
  EXPECT_EQ(first.interior_nodal, second.exterior_nodal);
  EXPECT_EQ(first.exterior_nodal, second.interior_nodal);
  ASSERT_EQ(first.interior_nodal->nodes.size(), 21);
  ASSERT_EQ(first.exterior_nodal->nodes.size(), 21);
  for (std::size_t q = 0; q < 21; ++q) {
    for (std::size_t physical_axis = 0; physical_axis < 3; ++physical_axis) {
      EXPECT_NEAR(nodes(0, first.interior_nodal->nodes[q], physical_axis),
                  nodes(1, first.exterior_nodal->nodes[q], physical_axis), 1e-12);
    }
  }
}

// A discontinuous field exposes uncoupled interfaces even when constants are preserved.
// For x advection the mass entering each fine cell equals its projected interface area.
template <std::size_t Dimension>
void check_split_flux(const mesh::Mesh& mesh, double fraction) {
  using Solver = dg::solver::LinearDG<Dimension>;
  const dg::Space space(mesh, std::vector<unsigned>{2, 3, 2});
  const dg::Integration integration(space, dg::FaceMatching::Geometric);
  // Check all normal components, including the varying ones on warped faces.
  const auto& coarse = integration.cell(0);
  std::vector<std::size_t> mortar_counts(coarse.local_face_count());
  for (const auto& face : coarse.face_rules()) {
    ASSERT_LT(face.local_face, mortar_counts.size());
    ++mortar_counts[face.local_face];
  }
  EXPECT_TRUE(std::ranges::any_of(mortar_counts, [](std::size_t count) { return count > 1; }));
  for (const auto& face : coarse.face_rules()) {
    if (mortar_counts[face.local_face] > 1) {
      EXPECT_THROW(face.nodal_lift_scale(), std::logic_error);
    }
  }
  const std::array stiffness{coarse.stiffness_x(), coarse.stiffness_y(), coarse.stiffness_z()};
  for (std::size_t axis = 0; axis < Dimension; ++axis) {
    dg::Integration::Matrix boundary = xt::zeros<double>(stiffness[axis].shape());
    for (const auto& face : coarse.face_rules()) {
      const auto& trace = face.interior->trace;
      auto weighted = trace;
      for (std::size_t q = 0; q < face.point_count(); ++q) {
        xt::row(weighted, q) *= face.physical_weight(q) * face.normal(q)[axis];
      }
      boundary += xt::linalg::dot(xt::transpose(trace), weighted);
    }
    EXPECT_TRUE(
        xt::allclose(boundary, stiffness[axis] + xt::transpose(stiffness[axis]), 0.0, 1e-10));
  }

  const dg::Field u{"u"};
  const dg::EquationSystem equations({u}, {dg::dt(u) == -dg::dx(u)});
  for (const auto face_integration :
       {dg::solver::FaceIntegration::Quadrature, dg::solver::FaceIntegration::Nodal}) {
    const Solver solver(space, equations,
                        typename Solver::Policies{.flux = Solver::rusanov([](const auto& normal) {
                                                    return std::abs(normal[0]);
                                                  }),
                                                  .face_integration = face_integration,
                                                  .face_matching = dg::FaceMatching::Geometric});
    auto state = solver.zero_state();
    auto& group = state.groups[coarse.group_index];
    for (std::size_t node = 0; node < coarse.node_count(); ++node) {
      group(coarse.group_cell_index, node, 0) = 1.0;
    }
    auto rhs = solver.rhs(state);
    const std::array expected{0.0, fraction, 1.0 - fraction};
    for (std::size_t index = 0; index < expected.size(); ++index) {
      const auto& cell = integration.cell(index);
      const auto mass = cell.mass();
      double rate = 0;
      for (std::size_t i = 0; i < cell.node_count(); ++i) {
        for (std::size_t j = 0; j < cell.node_count(); ++j) {
          rate += mass(i, j) * rhs.groups[cell.group_index](cell.group_cell_index, j, 0);
        }
      }
      EXPECT_NEAR(rate, expected[index], 1e-10);
    }

    // Use a field represented by the geometry map so the exact derivative is recovered.
    const bool quadratic_geometry = space.geometry().cell(0).order() == 2;
    for (const auto [g, elements] : std::views::enumerate(space.element_groups())) {
      for (std::size_t c = 0; c < elements.cell_indices.size(); ++c) {
        for (std::size_t n = 0; n < elements.nodes.shape()[1]; ++n) {
          const double x = elements.nodes(c, n, 0);
          state.groups[g](c, n, 0) = (quadratic_geometry ? x : x * x) + elements.nodes(c, n, 1);
        }
      }
    }
    rhs = solver.rhs(state);
    for (const auto [g, elements] : std::views::enumerate(space.element_groups())) {
      for (std::size_t c = 0; c < elements.cell_indices.size(); ++c) {
        for (std::size_t n = 0; n < elements.nodes.shape()[1]; ++n) {
          const double expected = quadratic_geometry ? -1.0 : -2 * elements.nodes(c, n, 0);
          EXPECT_NEAR(rhs.groups[g](c, n, 0), expected, 5e-10);
        }
      }
    }
  }
}

TEST(DGIntegrationDimensionTest, split_edge_couples_distorted_and_affine_quads) {
  const auto quad = mesh::get_cell_type(mesh::CellKind::Quadrilateral);
  const mesh::Mesh mesh{
      mesh::Topology({{0, 1, 2, 3}, {1, 4, 5, 6}, {6, 5, 7, 2}}, {quad, quad, quad}),
      mesh::Geometry({0, 0, 1, 0, 1, 1, -0.2, 1, 2, 0, 2, 0.3, 1, 0.3, 2, 1}, 2)};
  check_split_flux<2>(mesh, 0.3);
}

TEST(DGIntegrationDimensionTest, split_warped_hex_face_uses_pointwise_normals_and_weights) {
  const auto hex = mesh::get_cell_type(mesh::CellKind::Hexahedron);
  // The common bilinear face is x = 1 + 0.2 y z, divided at y = 0.3.
  const mesh::Mesh mesh{
      mesh::Topology(
          {{0, 1, 2, 3, 4, 5, 6, 7}, {1, 8, 9, 10, 5, 11, 12, 13}, {10, 9, 14, 2, 13, 12, 15, 6}},
          {hex, hex, hex}),
      mesh::Geometry(
          {0, 0, 0, 1, 0,   0, 1, 1,   0, 0, 1, 0, 0, 0,   1, 1,    0,   1, 1.2, 1, 1, 0, 1, 1,
           2, 0, 0, 2, 0.3, 0, 1, 0.3, 0, 2, 0, 1, 2, 0.3, 1, 1.06, 0.3, 1, 2,   1, 0, 2, 1, 1},
          3)};
  check_split_flux<3>(mesh, 0.3);
}

// Generate all three lattices independently, including their coincident corner IDs.
template <std::size_t Dimension>
mesh::Mesh curved_split_mesh() {
  std::vector<double> coordinates;
  std::vector<std::vector<std::size_t>> nodes(3), corners(3);
  for (std::size_t cell = 0; cell < 3; ++cell) {
    auto& lattice = nodes[cell];
    for (int k = 0; k < (Dimension == 3 ? 3 : 1); ++k) {
      for (int j = 0; j < 3; ++j) {
        const auto y = cell == 0 ? j * 0.5 : (cell - 1) * 0.5 + j * 0.25;
        const auto z = k * 0.5;
        const auto curve = 1 + 0.3 * y * (1 - y) * (1 + z);
        for (int i = 0; i < 3; ++i) {
          const auto x = cell == 0 ? 0.5 * i * curve : std::lerp(curve, 2.0, 0.5 * i);
          lattice.push_back(coordinates.size() / Dimension);
          coordinates.insert(coordinates.end(), {x, y});
          if constexpr (Dimension == 3) coordinates.push_back(z);
        }
      }
    }
    for (auto index : {0, 2, 8, 6}) corners[cell].push_back(lattice[index]);
    if constexpr (Dimension == 3) {
      for (auto index : {18, 20, 26, 24}) corners[cell].push_back(lattice[index]);
    }
  }
  const auto kind = Dimension == 3 ? mesh::CellKind::Hexahedron : mesh::CellKind::Quadrilateral;
  return {mesh::Topology(std::move(corners), {kind, kind, kind}),
          mesh::Geometry(std::move(coordinates), Dimension, std::move(nodes))};
}

TEST(DGIntegrationDimensionTest, two_quadratic_quads_cover_a_curved_parent_edge) {
  check_split_flux<2>(curved_split_mesh<2>(), 0.5);
}

TEST(DGIntegrationDimensionTest, two_quadratic_hexes_cover_a_curved_parent_face) {
  check_split_flux<3>(curved_split_mesh<3>(), 0.5);
}

TEST(DGIntegrationDimensionTest, two_tetrahedra_cover_a_planar_hexahedron_face) {
  const auto hex = mesh::get_cell_type(mesh::CellKind::Hexahedron);
  const auto tet = mesh::get_cell_type(mesh::CellKind::Tetrahedron);
  const mesh::Mesh mesh{
      mesh::Topology({{0, 1, 2, 3, 4, 5, 6, 7}, {1, 2, 6, 8}, {1, 6, 5, 8}}, {hex, tet, tet}),
      mesh::Geometry(
          {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 2, 0.5, 0.5},
          3)};
  check_split_flux<3>(mesh, 0.5);
}

TEST(DGCurvedIntegration, cubic_quadrilateral_uses_geometry_order_independently) {
  std::vector<double> coordinates;
  std::vector<std::size_t> lattice;
  for (unsigned j = 0; j <= 3; ++j) {
    for (unsigned i = 0; i <= 3; ++i) {
      const auto x = i / 3.0;
      coordinates.insert(coordinates.end(), {x, j / 3.0 * (1 + 0.25 * x * (1 - x * x))});
      lattice.push_back(lattice.size());
    }
  }
  const mesh::Mesh mesh{mesh::Topology({{0, 3, 15, 12}}, {mesh::CellKind::Quadrilateral}),
                        mesh::Geometry(std::move(coordinates), 2, {lattice})};
  for (unsigned p : {1, 3, 4}) {
    const dg::Space space(mesh, p);
    const dg::Integration integration(space);
    const auto& geometry = space.geometry().cell(0);
    EXPECT_EQ(geometry.order(), 3u);
    EXPECT_NEAR(geometry.evaluate({1, 0, 0}).point[1], 1.09375, 1e-12);
    EXPECT_NEAR(xt::sum(integration.cell(0).mass())(), 1.0625, 1e-11);
  }
}

TEST(DGCurvedIntegration, rejects_curves_that_only_share_endpoints) {
  const auto tri = mesh::CellKind::Triangle;
  // Cell 0 curves the shared diagonal while cell 1 leaves it straight.
  const mesh::Mesh mesh{mesh::Topology({{0, 1, 2}, {1, 3, 2}}, {tri, tri}),
                        mesh::Geometry({0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0, 0.5, 0.55, 0, 0.5}, 2,
                                       {{0, 4, 1, 6, 5, 2}, {}})};
  const dg::Space space(mesh, 2);
  EXPECT_THROW(dg::Integration{space}, std::invalid_argument);
}

TEST(DGCurvedIntegration, curved_hex_faces_and_volume_agree) {
  std::vector<double> coordinates;
  std::vector<std::size_t> lattice;
  for (unsigned k = 0; k <= 2; ++k) {
    for (unsigned j = 0; j <= 2; ++j) {
      for (unsigned i = 0; i <= 2; ++i) {
        const double x = 0.5 * i, y = 0.5 * j, z = 0.5 * k;
        coordinates.insert(coordinates.end(), {x, y, z * (1 + x * (1 - x) * y * (1 - y))});
        lattice.push_back(lattice.size());
      }
    }
  }
  const mesh::Mesh mesh{
      mesh::Topology({{0, 2, 8, 6, 18, 20, 26, 24}}, {mesh::CellKind::Hexahedron}),
      mesh::Geometry(std::move(coordinates), 3, {lattice})};
  const dg::Space space(mesh, 2);
  const dg::Integration integration(space);
  const auto& cell = integration.cell(0);
  EXPECT_NEAR(xt::sum(cell.mass())(), 1 + 1.0 / 36, 1e-12);
  EXPECT_NEAR(space.geometry().cell(0).evaluate({1, 0, 0}).point[2], 1.0625, 1e-12);
  double projected = 0;
  const auto& top = cell.face_rules()[1];
  const auto inverse_mass = cell.inverse_mass();
  for (std::size_t q = 0; q < top.point_count(); ++q)
    projected += top.normal(q)[2] * top.physical_weight(q);
  for (std::size_t q = 0; q < top.point_count(); ++q) {
    for (std::size_t i = 0; i < cell.node_count(); ++i) {
      double lift = 0;
      for (std::size_t j = 0; j < cell.node_count(); ++j) {
        lift += inverse_mass(i, j) * top.interior->trace(q, j) * top.physical_weight(q);
      }
      EXPECT_NEAR(top.physical_lift(q, i), lift, 1e-11);
    }
  }
  EXPECT_NEAR(projected, 1.0, 1e-12);
}

TEST(DGCurvedIntegration, rejects_a_folded_quadratic_triangle) {
  const mesh::Mesh mesh{
      mesh::Topology({{0, 1, 2}}, {mesh::CellKind::Triangle}),
      mesh::Geometry({0, 0, 1, 0, 0, 1, 0.5, 0.9, 0.5, 0.5, 0, 0.5}, 2, {{0, 3, 1, 5, 4, 2}})};
  EXPECT_THROW(dg::Geometry{mesh}, std::invalid_argument);
}

INSTANTIATE_TEST_SUITE_P(Orientations, DGIntegrationTest, ::testing::Bool());

}  // namespace
}  // namespace oiseau
