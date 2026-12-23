// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <utility>
#include <vector>
#include <xtensor/core/xmath.hpp>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau {
namespace {

mesh::Mesh warped_quadrilateral() {
  constexpr std::array reference_vertices = {std::array{-1.0, -1.0}, std::array{1.0, -1.0},
                                             std::array{1.0, 1.0}, std::array{-1.0, 1.0}};
  std::vector<double> coordinates;
  for (const auto& point : reference_vertices) {
    const auto [r, s] = point;
    coordinates.push_back(r + 0.2 * r * s);
    coordinates.push_back(s + 0.1 * r * s);
  }
  return {mesh::Topology({{0, 1, 2, 3}}, {mesh::get_cell_type(mesh::CellKind::Quadrilateral)}),
          mesh::Geometry(std::move(coordinates), 2)};
}

mesh::Mesh warped_hexahedron() {
  constexpr std::array reference_vertices = {
      std::array{-1.0, -1.0, -1.0}, std::array{1.0, -1.0, -1.0}, std::array{1.0, 1.0, -1.0},
      std::array{-1.0, 1.0, -1.0},  std::array{-1.0, -1.0, 1.0}, std::array{1.0, -1.0, 1.0},
      std::array{1.0, 1.0, 1.0},    std::array{-1.0, 1.0, 1.0}};
  std::vector<double> coordinates;
  for (const auto& point : reference_vertices) {
    const auto [r, s, t] = point;
    coordinates.push_back(r + 0.1 * r * s);
    coordinates.push_back(s + 0.1 * s * t);
    coordinates.push_back(t + 0.1 * t * r);
  }
  return {
      mesh::Topology({{0, 1, 2, 3, 4, 5, 6, 7}}, {mesh::get_cell_type(mesh::CellKind::Hexahedron)}),
      mesh::Geometry(std::move(coordinates), 3)};
}

mesh::Mesh curved_triangle() {
  std::vector<double> coordinates;
  std::vector<std::size_t> geometry_nodes;
  for (unsigned j = 0; j <= 2; ++j) {
    for (unsigned i = 0; i <= 2 - j; ++i) {
      const auto x = 0.5 * i;
      const auto y = 0.5 * j;
      coordinates.push_back(x + 0.2 * x * y);
      coordinates.push_back(y + 0.1 * x * y);
      geometry_nodes.push_back(geometry_nodes.size());
    }
  }
  return {mesh::Topology({{0, 2, 5}}, {mesh::get_cell_type(mesh::CellKind::Triangle)}),
          mesh::Geometry(std::move(coordinates), 2,
                         std::vector<std::vector<std::size_t>>{std::move(geometry_nodes)})};
}

mesh::Mesh curved_interval() {
  std::vector<double> coordinates;
  for (const auto x : {0.0, 0.5, 1.0}) coordinates.push_back(x + 0.2 * x * (1.0 - x));
  return {
      mesh::Topology({{0, 2}}, {mesh::get_cell_type(mesh::CellKind::Interval)}),
      mesh::Geometry(std::move(coordinates), 1, std::vector<std::vector<std::size_t>>{{0, 1, 2}})};
}

mesh::Mesh curved_tetrahedron() {
  std::vector<double> coordinates;
  std::vector<std::size_t> geometry_nodes;
  for (unsigned k = 0; k <= 2; ++k) {
    for (unsigned j = 0; j <= 2 - k; ++j) {
      for (unsigned i = 0; i <= 2 - j - k; ++i) {
        const auto x = 0.5 * i;
        const auto y = 0.5 * j;
        const auto z = 0.5 * k;
        coordinates.push_back(x + 0.1 * x * y);
        coordinates.push_back(y + 0.1 * y * z);
        coordinates.push_back(z + 0.1 * z * x);
        geometry_nodes.push_back(geometry_nodes.size());
      }
    }
  }
  return {mesh::Topology({{0, 2, 5, 9}}, {mesh::get_cell_type(mesh::CellKind::Tetrahedron)}),
          mesh::Geometry(std::move(coordinates), 3,
                         std::vector<std::vector<std::size_t>>{std::move(geometry_nodes)})};
}

void expect_linear_coordinates_have_exact_strong_derivatives(const dg::Space::ElementGroup& group,
                                                             const dg::Integration::CellRule& cell,
                                                             std::size_t dimension,
                                                             double expected_measure) {
  ASSERT_TRUE(cell.mapped);
  const auto& mapped = *cell.mapped;
  const auto node_count = group.nodes.shape()[1];
  ASSERT_EQ(mapped.mass.shape()[0], node_count);
  ASSERT_EQ(mapped.mass.shape()[1], node_count);
  EXPECT_NEAR(xt::sum(mapped.mass)(), expected_measure, 1e-12);

  for (std::size_t i = 0; i < node_count; ++i) {
    for (std::size_t j = 0; j < node_count; ++j) {
      double product = 0.0;
      for (std::size_t k = 0; k < node_count; ++k) {
        product += mapped.mass(i, k) * mapped.inverse_mass(k, j);
      }
      EXPECT_NEAR(product, i == j ? 1.0 : 0.0, 1e-11);
    }
  }

  for (std::size_t derivative_axis = 0; derivative_axis < dimension; ++derivative_axis) {
    ASSERT_EQ(mapped.derivative[derivative_axis].shape()[0], node_count);
    ASSERT_EQ(mapped.derivative[derivative_axis].shape()[1], node_count);
    for (std::size_t coordinate_axis = 0; coordinate_axis < dimension; ++coordinate_axis) {
      for (std::size_t row = 0; row < node_count; ++row) {
        double derivative = 0.0;
        for (std::size_t column = 0; column < node_count; ++column) {
          derivative += mapped.derivative[derivative_axis](row, column) *
                        group.nodes(cell.group_cell_index, column, coordinate_axis);
        }
        EXPECT_NEAR(derivative, derivative_axis == coordinate_axis ? 1.0 : 0.0, 1e-10);
      }
    }
  }
}

TEST(DGMappedVolumeTest, non_affine_quadrilateral_uses_physical_tensor_quadrature) {
  auto mesh = warped_quadrilateral();
  const dg::Space space(mesh, {1});
  const dg::Integration integration(space);
  const auto& cell = integration.cell(0);

  expect_linear_coordinates_have_exact_strong_derivatives(space.element_groups()[0], cell, 2, 4.0);
}

TEST(DGMappedVolumeTest, non_affine_hexahedron_uses_physical_tensor_quadrature) {
  auto mesh = warped_hexahedron();
  const dg::Space space(mesh, {1});
  const dg::Integration integration(space);
  const auto& cell = integration.cell(0);

  expect_linear_coordinates_have_exact_strong_derivatives(space.element_groups()[0], cell, 3, 8.0);
}

TEST(DGMappedVolumeTest, curved_triangle_uses_exact_simplex_quadrature) {
  auto mesh = curved_triangle();
  const dg::Space space(mesh, 2);
  const dg::Integration integration(space);
  const auto& cell = integration.cell(0);

  expect_linear_coordinates_have_exact_strong_derivatives(space.element_groups()[0], cell, 2, 0.55);
}

TEST(DGMappedVolumeTest, curved_interval_uses_exact_volume_quadrature) {
  auto mesh = curved_interval();
  const dg::Space space(mesh, 2);
  const dg::Integration integration(space);

  expect_linear_coordinates_have_exact_strong_derivatives(space.element_groups()[0],
                                                          integration.cell(0), 1, 1.0);
}

TEST(DGMappedVolumeTest, curved_tetrahedron_uses_duffy_quadrature) {
  auto mesh = curved_tetrahedron();
  const dg::Space space(mesh, 2);
  const dg::Integration integration(space);
  const auto& cell = integration.cell(0);
  constexpr double volume = 1.0 / 6.0 + 0.3 / 24.0 + 0.03 / 120.0 + 0.002 / 720.0;

  expect_linear_coordinates_have_exact_strong_derivatives(space.element_groups()[0], cell, 3,
                                                          volume);
}

}  // namespace
}  // namespace oiseau
