// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "oiseau/dg/space.hpp"
#include "oiseau/io/gmsh.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace oiseau {
namespace {

std::string triangle_mesh(const std::string& vertices, const std::string& nodes) {
  return "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n" + nodes +
         "\n$EndNodes\n$Elements\n1 1 1 1\n2 1 2 1\n1 " + vertices + "\n$EndElements";
}

void expect_unit_right_triangle(const std::string& input) {
  auto mesh = io::gmsh_read_from_string(input);
  const auto cells = mesh.topology().conn();
  ASSERT_EQ(cells.size(), 1u);
  const auto& vertices = cells.front();
  ASSERT_EQ(vertices.size(), 3u);
  for (const auto vertex : vertices) {
    ASSERT_LT(vertex, mesh.geometry().x().size() / mesh.geometry().dim());
  }
  const auto a = mesh.geometry().x_at(vertices[0]);
  const auto b = mesh.geometry().x_at(vertices[1]);
  const auto c = mesh.geometry().x_at(vertices[2]);
  EXPECT_EQ(a[0], 0.0);
  EXPECT_EQ(a[1], 0.0);
  EXPECT_EQ(b[0], 1.0);
  EXPECT_EQ(b[1], 0.0);
  EXPECT_EQ(c[0], 0.0);
  EXPECT_EQ(c[1], 1.0);
  const double twice_area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  EXPECT_EQ(0.5 * twice_area, 0.5);
}

TEST(test_io, gmsh_preserves_curved_geometry_separately_from_topology) {
  // Sparse tags, one linear boundary tag and a complete quadratic volume cell.
  const auto mesh = io::gmsh_read_from_string(R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 6 10 60
2 1 0 6
10 20 30 40 50 60
0 0 0
1 0 0
0 1 0
0.5 -0.15 0
0.5 0.5 0
0 0.5 0
$EndNodes
$Elements
2 2 1 2
1 2 1 1
1 20 30
2 1 9 1
2 10 20 30 40 50 60
$EndElements)");
  EXPECT_EQ(mesh.topology().conn()[1], (std::vector<std::size_t>{0, 1, 2}));
  const auto nodes = mesh.geometry().cell_nodes();
  ASSERT_EQ(nodes.size(), 2u);
  EXPECT_TRUE(nodes[0].empty());
  EXPECT_EQ(nodes[1], (std::vector<std::size_t>{0, 3, 1, 5, 4, 2}));
  const dg::Space space(mesh, 3);
  const auto& cell = space.geometry().cell(1);
  EXPECT_EQ(cell.order(), 2u);
  EXPECT_NEAR(cell.evaluate({0, -1, 0}).point[1], -0.15, 1e-13);
}

TEST(test_io, gmsh_resolves_reordered_node_tags) {
  expect_unit_right_triangle(triangle_mesh("1 2 3", R"(1 4 1 4
2 1 0 4
4 1 2 3
0 2 0
0 0 0
1 0 0
0 1 0)"));
}

TEST(test_io, gmsh_resolves_sparse_node_tags_across_blocks) {
  expect_unit_right_triangle(triangle_mesh("10 900 30", R"(2 3 10 900
0 1 0 1
900
1 0 0
2 1 0 2
30 10
0 1 0
0 0 0)"));
}

TEST(test_io, gmsh_rejects_duplicate_node_tags_across_blocks) {
  const auto input = triangle_mesh("1 2 3", R"(2 4 1 3
0 1 0 1
2
1 0 0
2 1 0 3
1 2 3
0 0 0
0 2 0
0 1 0)");
  EXPECT_THROW(io::gmsh_read_from_string(input), std::runtime_error);
}

TEST(test_io, gmsh_rejects_missing_node_tags) {
  const auto input = triangle_mesh("1 2 3", R"(1 3 1 4
2 1 0 3
1 4 3
0 0 0
1 0 0
0 1 0)");
  EXPECT_THROW(io::gmsh_read_from_string(input), std::runtime_error);
}

TEST(test_io, gmsh_read_from_string_3d_tetra_block) {
  // Unit cube split into five tetrahedra. Labels are 1-based Gmsh node tags.
  // Front: y = 0; back: y = 1; bottom: z = 0; top: z = 1.
  //
  //       8-------7
  //      /|      /|
  //     5-------6 |
  //     | 4-----|-3
  //     |/      |/
  //     1-------2
  //
  // Face diagonals (2,4), (2,5), (2,7), (4,5), (4,7), (5,7) bound
  // the central tetrahedron (2,4,5,7). The four corner tetrahedra are
  // (1,2,4,5), (2,3,4,7), (2,5,6,7), and (4,5,7,8).
  std::string str =
      R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 8 1 8
3 0 0 8
1
2
3
4
5
6
7
8
0.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00
1.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00
1.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00
0.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00
0.0000000000000000e+00 0.0000000000000000e+00 1.0000000000000000e+00
1.0000000000000000e+00 0.0000000000000000e+00 1.0000000000000000e+00
1.0000000000000000e+00 1.0000000000000000e+00 1.0000000000000000e+00
0.0000000000000000e+00 1.0000000000000000e+00 1.0000000000000000e+00
$EndNodes
$Elements
1 5 1 5
3 0 4 5
1 1 2 4 5
2 2 3 4 7
3 2 4 5 7
4 2 5 6 7
5 4 5 7 8
$EndElements)";
  mesh::Mesh mesh = io::gmsh_read_from_string(str);
  auto conn = mesh.topology().conn();
  std::vector<std::vector<size_t>> actual(conn.begin(), conn.end());
  std::vector<std::vector<size_t>> expected = {
      {0, 1, 3, 4}, {1, 2, 3, 6}, {1, 3, 4, 6}, {1, 4, 5, 6}, {3, 4, 6, 7}};
  EXPECT_EQ(actual, expected);
}

TEST(test_io, gmsh_read_from_string_3d_tetra_hexa_block) {
  // One hexahedron and two tetrahedra. Labels are 1-based Gmsh node tags.
  // Exploded views: repeated tags denote the same vertex.
  /*
         8-------7             2               12
        /|      /|            /|\             /|\
       5-------6 |           / | \           / | \
       | 4-----|-3          3--|--9          3--|--9
       |/      |/            \ | /           \ | /
       1-------2              \|/             \|/
                               6               6
  */
  // Hexahedron: 0 <= x <= 0.5, 0 <= y,z <= 1; front: y = 0, top: z = 1.
  // Tetrahedra: (2,9,3,6) and (6,3,9,12), sharing face (3,6,9).
  // The first tetrahedron meets the hexahedron on face (2,3,6).
  // Nodes 9 = (1,0,0), 12 = (1,1,1); nodes 10 and 11 are unused.
  // The tetrahedra occupy only part of the cube's right half (0.5 <= x <= 1).
  std::string str =
      R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Entities
0 0 0 2
1 0 0 0 0 0 0 1 1 0
2 0 0 0 0 0 0 1 2 0
$EndEntities
$Nodes
2 12 1 12
3 1 0 8
1
2
3
4
5
6
7
8
0.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00
5.0000000000000000e-01 0.0000000000000000e+00 0.0000000000000000e+00
5.0000000000000000e-01 1.0000000000000000e+00 0.0000000000000000e+00
0.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00
0.0000000000000000e+00 0.0000000000000000e+00 1.0000000000000000e+00
5.0000000000000000e-01 0.0000000000000000e+00 1.0000000000000000e+00
5.0000000000000000e-01 1.0000000000000000e+00 1.0000000000000000e+00
0.0000000000000000e+00 1.0000000000000000e+00 1.0000000000000000e+00
3 2 0 4
9
10
11
12
1.0000000000000000e+00 0.0000000000000000e+00 0.0000000000000000e+00
1.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00
1.0000000000000000e+00 0.0000000000000000e+00 1.0000000000000000e+00
1.0000000000000000e+00 1.0000000000000000e+00 1.0000000000000000e+00
$EndNodes
$Elements
2 3 1 3
3 1 5 1
1 1 2 3 4 5 6 7 8
3 2 4 2
2 2 9 3 6
3 6 3 9 12
$EndElements)";
  mesh::Mesh mesh = io::gmsh_read_from_string(str);
  auto conn = mesh.topology().conn();
  std::vector<std::vector<size_t>> actual(conn.begin(), conn.end());
  std::vector<std::vector<size_t>> expected = {
      {0, 1, 2, 3, 4, 5, 6, 7}, {1, 8, 2, 5}, {5, 2, 8, 11}};
  EXPECT_EQ(actual, expected);
}

TEST(test_io, gmsh_celltype_to_oiseau_celltype) {
  EXPECT_EQ(io::detail::gmsh_celltype_to_oiseau_celltype(15),
            mesh::get_cell_type(mesh::CellKind::Point));
  EXPECT_EQ(io::detail::gmsh_celltype_to_oiseau_celltype(2),
            mesh::get_cell_type(mesh::CellKind::Triangle));
  EXPECT_THROW(io::detail::gmsh_celltype_to_oiseau_celltype(420), std::runtime_error);
}

}  // namespace
}  // namespace oiseau
