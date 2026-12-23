// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau {
namespace {

using mesh::Geometry;

TEST(test_mesh_geometry, infers_dimension_and_stores_points_in_order) {
  Geometry plane{{1, 2}, {3, 4}};
  EXPECT_EQ(plane.dim(), 2u);
  EXPECT_TRUE(std::ranges::equal(plane.x(), std::array{1.0, 2.0, 3.0, 4.0}));
  EXPECT_TRUE(std::ranges::equal(plane.x_at(1), std::array{3.0, 4.0}));

  const Geometry line{{1}, {2}};
  EXPECT_EQ(line.dim(), 1u);
  EXPECT_TRUE(std::ranges::equal(line.x(), std::array{1.0, 2.0}));
}

TEST(test_mesh_geometry, rejects_empty_and_ragged_point_lists) {
  EXPECT_THROW(Geometry({}), std::invalid_argument);
  EXPECT_THROW(Geometry({{}}), std::invalid_argument);
  EXPECT_THROW(Geometry({{1, 2}, {3}}), std::invalid_argument);
}

TEST(test_mesh_geometry, infers_and_validates_geometry_order_against_topology) {
  auto topology = mesh::Topology({{0, 2, 8, 6}}, {mesh::CellKind::Quadrilateral});
  auto geometry = Geometry(std::vector<double>(18), 2, {{0, 1, 2, 3, 4, 5, 6, 7, 8}});
  const mesh::Mesh mesh(std::move(topology), std::move(geometry));
  EXPECT_EQ(mesh.geometry_order(0), 2u);
  EXPECT_THROW(mesh.geometry_order(1), std::out_of_range);

  auto changed = mesh;
  changed.topology().conn()[0] = {0, 1, 2, 3};
  EXPECT_THROW(changed.geometry_order(0), std::invalid_argument);
}

TEST(test_mesh_geometry, rejects_invalid_geometry_rows_at_mesh_construction) {
  auto topology = mesh::Topology({{0, 1, 2, 3}}, {mesh::CellKind::Quadrilateral});
  EXPECT_EQ(mesh::Mesh(topology, Geometry(std::vector<double>(8), 2)).geometry_order(0), 1u);
  EXPECT_THROW(mesh::Mesh(topology, Geometry(std::vector<double>(8), 2, {{}, {}})),
               std::invalid_argument);
  auto wrong_count = Geometry(std::vector<double>(10), 2, {{0, 1, 2, 3, 4}});
  EXPECT_THROW(mesh::Mesh(topology, wrong_count), std::invalid_argument);
  EXPECT_THROW(mesh::Mesh(mesh::Topology({{0, 1, 2, 3}}, {mesh::CellKind::Quadrilateral}),
                          Geometry(std::vector<double>(18), 2, {{0, 1, 2, 3, 4, 5, 6, 7, 8}})),
               std::invalid_argument);
}

}  // namespace
}  // namespace oiseau
