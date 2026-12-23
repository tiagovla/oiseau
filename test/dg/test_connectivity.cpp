// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau {
namespace {

using dg::Connectivity;
using mesh::CellKind;
using mesh::Geometry;
using mesh::get_cell_type;
using mesh::Mesh;
using mesh::Topology;

Mesh mixed_mesh(std::vector<std::size_t> triangle_vertices) {
  // Cell 0 is the quad. Cell 1 is its bottom edge. Cell 2 is the triangle.
  // 3-------2
  // |       | \
  // |       |  4
  // |       | /
  // 0-------1
  return {Topology({{0, 1, 2, 3}, {0, 1}, std::move(triangle_vertices)},
                   {get_cell_type(CellKind::Quadrilateral), get_cell_type(CellKind::Interval),
                    get_cell_type(CellKind::Triangle)}),
          Geometry({0, 0, 1, 0, 1, 2, 0, 2, 2, 1}, 2)};
}

Mesh subdivided_edge_mesh() {
  // Cell 0 has one long edge. Cells 1 and 3 cover its lower and upper halves.
  return {Topology({{0, 1, 2, 3}, {4, 5, 7}, {5, 6, 7}, {8, 9, 10, 11}},
                   {CellKind::Quadrilateral, CellKind::Triangle, CellKind::Triangle,
                    CellKind::Quadrilateral}),
          Geometry({0, 0, 1, 0, 1, 2, 0, 2, 1, 0, 2, 0, 2, 1, 1, 1, 1, 1, 2, 1, 2, 2, 1, 2}, 2)};
}

Mesh nested_hex_mesh(double warp) {
  std::vector<double> coordinates;
  const auto add_hex = [&](double x0, double x1, double z0, double z1) {
    for (const auto point : std::vector<std::array<double, 3>>{{x0, 0, z0},
                                                               {x1, 0, z0},
                                                               {x1, 1, z0},
                                                               {x0, 1, z0},
                                                               {x0, 0, z1},
                                                               {x1, 0, z1},
                                                               {x1, 1, z1},
                                                               {x0, 1, z1}}) {
      coordinates.push_back(point[0] + warp * point[1] * point[2]);
      coordinates.push_back(point[1]);
      coordinates.push_back(point[2]);
    }
  };
  add_hex(0, 1, 0, 2);
  add_hex(1, 2, 0, 1);
  add_hex(1, 2, 1, 2);
  return {Topology({{0, 1, 2, 3, 4, 5, 6, 7},
                    {8, 9, 10, 11, 12, 13, 14, 15},
                    {16, 17, 18, 19, 20, 21, 22, 23}},
                   {CellKind::Hexahedron, CellKind::Hexahedron, CellKind::Hexahedron}),
          Geometry(std::move(coordinates), 3)};
}

TEST(test_dg_connectivity, mixed_cells_store_both_directions_of_a_reversed_shared_edge) {
  auto mesh = mixed_mesh({2, 4, 1});
  const Connectivity connectivity(mesh);

  const auto quad_faces = connectivity.faces(0);
  const auto triangle_faces = connectivity.faces(2);
  ASSERT_EQ(quad_faces.size(), 4);
  ASSERT_EQ(triangle_faces.size(), 3);

  // Local face 1 runs from vertex 1 to 2 on the quad and from 2 to 1 on the triangle.
  const auto& quad_to_triangle = quad_faces[1];
  EXPECT_FALSE(quad_to_triangle.is_boundary());
  EXPECT_EQ(quad_to_triangle.exact.value().neighbor_cell, 2);
  EXPECT_EQ(quad_to_triangle.exact.value().neighbor_face, 1);
  EXPECT_EQ(quad_to_triangle.exact.value().vertex_permutation, (std::vector<std::size_t>{1, 0}));

  const auto& triangle_to_quad = triangle_faces[1];
  EXPECT_FALSE(triangle_to_quad.is_boundary());
  EXPECT_EQ(triangle_to_quad.exact.value().neighbor_cell, 0);
  EXPECT_EQ(triangle_to_quad.exact.value().neighbor_face, 1);
  EXPECT_EQ(triangle_to_quad.exact.value().vertex_permutation, (std::vector<std::size_t>{1, 0}));
}

TEST(test_dg_connectivity, rebuilds_const_adjacency_after_edits_through_a_retained_view) {
  Mesh mesh{Topology({{0, 1}, {1, 2}}, {CellKind::Interval, CellKind::Interval}),
            Geometry({0, 1, 2, 3}, 1)};
  auto cells = mesh.topology().conn();
  const auto& source = std::as_const(mesh);
  const Connectivity original(source);
  EXPECT_EQ(original.faces(0)[1].exact.value().neighbor_cell, 1u);

  cells[1] = {2, 3};
  const Connectivity rebuilt(source);
  EXPECT_TRUE(rebuilt.faces(0)[1].is_boundary());
  EXPECT_EQ(source.topology().e_to_e()[0][1], 0u);
  EXPECT_EQ(source.topology().e_to_f()[0][1], 1u);
  EXPECT_EQ(original.faces(0)[1].exact.value().neighbor_cell, 1u);
}

TEST(test_dg_connectivity, aligned_shared_edges_keep_the_vertex_order) {
  auto mesh = mixed_mesh({4, 1, 2});
  const Connectivity connectivity(mesh);

  // The quad's face 1 and the triangle's face 0 both list vertices {1, 2}.
  const auto quad_faces = connectivity.faces(0);
  const auto triangle_faces = connectivity.faces(2);
  ASSERT_EQ(quad_faces.size(), 4);
  ASSERT_EQ(triangle_faces.size(), 3);
  EXPECT_EQ(quad_faces[1].exact.value().neighbor_cell, 2);
  EXPECT_EQ(quad_faces[1].exact.value().neighbor_face, 0);
  EXPECT_EQ(triangle_faces[0].exact.value().neighbor_cell, 0);
  EXPECT_EQ(triangle_faces[0].exact.value().neighbor_face, 1);
  const std::vector<std::size_t> same_order{0, 1};
  EXPECT_EQ(quad_faces[1].exact.value().vertex_permutation, same_order);
  EXPECT_EQ(triangle_faces[0].exact.value().vertex_permutation, same_order);
}

TEST(test_dg_connectivity, a_boundary_face_has_a_record_and_the_mesh_edge_has_an_empty_span) {
  auto mesh = mixed_mesh({2, 4, 1});
  const Connectivity connectivity(mesh);

  const auto quad_faces = connectivity.faces(0);
  ASSERT_EQ(quad_faces.size(), 4);
  const auto& bottom_face = quad_faces[0];
  EXPECT_TRUE(bottom_face.is_boundary());
  EXPECT_FALSE(bottom_face.exact);
  EXPECT_TRUE(bottom_face.mortars.empty());
  EXPECT_TRUE(connectivity.faces(1).empty());
}

TEST(test_dg_connectivity, face_lookup_rejects_an_out_of_range_cell_index) {
  auto mesh = mixed_mesh({2, 4, 1});
  const Connectivity connectivity(mesh);

  EXPECT_THROW(connectivity.faces(3), std::out_of_range);
}

TEST(test_dg_connectivity, intervals_share_an_endpoint_and_ignore_point_tags) {
  const auto interval = get_cell_type(CellKind::Interval);
  const auto point = get_cell_type(CellKind::Point);
  Mesh mesh{Topology({{0, 1}, {0}, {2, 1}}, {interval, point, interval}), Geometry({0, 2, 5}, 1)};
  const Connectivity connectivity(mesh);

  EXPECT_TRUE(connectivity.faces(1).empty());
  for (const std::size_t cell : {0, 2}) {
    const auto faces = connectivity.faces(cell);
    ASSERT_EQ(faces.size(), 2);
    EXPECT_TRUE(faces[0].is_boundary());
    EXPECT_EQ(faces[1].exact.value().neighbor_cell, 2 - cell);
    EXPECT_EQ(faces[1].exact.value().neighbor_face, 1);
    EXPECT_EQ(faces[1].exact.value().vertex_permutation, (std::vector<std::size_t>{0}));
  }
}

TEST(test_dg_connectivity, rejects_a_zero_dimensional_mesh) {
  Mesh mesh{Topology({{0}}, {get_cell_type(CellKind::Point)}), Geometry({0}, 1)};

  EXPECT_THROW(Connectivity{mesh}, std::invalid_argument);
}

TEST(test_dg_connectivity, rejects_an_edge_shared_by_three_cells) {
  const auto triangle = get_cell_type(CellKind::Triangle);
  // Three triangles all use the edge between vertices 0 and 1.
  Mesh mesh{Topology({{0, 1, 2}, {1, 0, 3}, {0, 1, 4}}, {triangle, triangle, triangle}),
            Geometry({0, 0, 2, 0, 0, 1, 0, -1, 2, 1}, 2)};

  EXPECT_THROW(Connectivity{mesh}, std::invalid_argument);
}

TEST(test_mesh_topology, rejects_two_faces_of_the_same_cell_with_the_same_vertices) {
  const auto interval = get_cell_type(CellKind::Interval);
  Topology topology({{0, 0}}, {interval});

  EXPECT_THROW(topology.calculate_connectivity(), std::invalid_argument);
}

TEST(test_mesh_topology, invalid_face_vertex_preserves_adjacency_from_previous_build) {
  const auto interval = get_cell_type(CellKind::Interval);
  Topology topology({{0, 1}, {1, 2}}, {interval, interval});
  topology.calculate_connectivity();

  topology.conn()[1] = {2};
  EXPECT_THROW(topology.calculate_connectivity(), std::invalid_argument);

  ASSERT_EQ(topology.e_to_e().size(), 2);
  ASSERT_EQ(topology.e_to_f().size(), 2);
  EXPECT_EQ(topology.e_to_e()[0], (std::vector<std::size_t>{0, 1}));
  EXPECT_EQ(topology.e_to_e()[1], (std::vector<std::size_t>{0, 1}));
  EXPECT_EQ(topology.e_to_f()[0], (std::vector<std::size_t>{0, 0}));
  EXPECT_EQ(topology.e_to_f()[1], (std::vector<std::size_t>{1, 1}));
}

TEST(test_dg_connectivity, tetrahedra_store_reciprocal_face_vertex_permutations) {
  const auto tetrahedron = get_cell_type(CellKind::Tetrahedron);
  const auto triangle = get_cell_type(CellKind::Triangle);
  // The tetrahedra share vertices 0, 1, and 2 on z = 0. Cell 1 is a boundary tag.
  Mesh mesh{Topology({{0, 1, 2, 3}, {0, 1, 3}, {1, 2, 0, 4}}, {tetrahedron, triangle, tetrahedron}),
            Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1}, 3)};
  const Connectivity connectivity(mesh);

  const auto first = connectivity.faces(0);
  const auto second = connectivity.faces(2);
  ASSERT_EQ(first.size(), 4);
  ASSERT_EQ(second.size(), 4);
  EXPECT_TRUE(connectivity.faces(1).empty());
  EXPECT_TRUE(first[0].is_boundary());
  EXPECT_EQ(first[3].exact.value().neighbor_cell, 2);
  EXPECT_EQ(first[3].exact.value().neighbor_face, 3);
  EXPECT_EQ(first[3].exact.value().vertex_permutation, (std::vector<std::size_t>{2, 0, 1}));
  EXPECT_EQ(second[3].exact.value().neighbor_cell, 0);
  EXPECT_EQ(second[3].exact.value().neighbor_face, 3);
  EXPECT_EQ(second[3].exact.value().vertex_permutation, (std::vector<std::size_t>{1, 2, 0}));
}

TEST(test_dg_connectivity, hexahedra_store_reciprocal_face_vertex_permutations) {
  const auto hexahedron = get_cell_type(CellKind::Hexahedron);
  // The first cube's top and the second cube's bottom share vertices 4 through 7.
  Mesh mesh{
      Topology({{0, 1, 2, 3, 4, 5, 6, 7}, {5, 6, 7, 4, 9, 10, 11, 8}}, {hexahedron, hexahedron}),
      Geometry({0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1,
                1, 1, 1, 0, 1, 1, 0, 0, 2, 1, 0, 2, 1, 1, 2, 0, 1, 2},
               3)};
  const Connectivity connectivity(mesh);

  const auto first = connectivity.faces(0);
  const auto second = connectivity.faces(1);
  ASSERT_EQ(first.size(), 6);
  ASSERT_EQ(second.size(), 6);
  EXPECT_TRUE(first[0].is_boundary());
  EXPECT_EQ(first[1].exact.value().neighbor_cell, 1);
  EXPECT_EQ(first[1].exact.value().neighbor_face, 0);
  EXPECT_EQ(first[1].exact.value().vertex_permutation, (std::vector<std::size_t>{3, 0, 1, 2}));
  EXPECT_EQ(second[0].exact.value().neighbor_cell, 0);
  EXPECT_EQ(second[0].exact.value().neighbor_face, 1);
  EXPECT_EQ(second[0].exact.value().vertex_permutation, (std::vector<std::size_t>{1, 2, 3, 0}));
}

TEST(test_dg_connectivity, geometric_matching_covers_a_subdivided_edge_reciprocally) {
  const auto mesh = subdivided_edge_mesh();
  const Connectivity vertex_id_connectivity(mesh);
  EXPECT_TRUE(vertex_id_connectivity.faces(0)[1].is_boundary());

  const Connectivity connectivity(mesh, dg::FaceMatching::Geometric);
  const auto& long_edge = connectivity.faces(0)[1];
  ASSERT_EQ(long_edge.mortars.size(), 2);
  EXPECT_FALSE(long_edge.is_boundary());
  EXPECT_FALSE(long_edge.exact);
  for (const auto& mortar : long_edge.mortars) {
    ASSERT_EQ(mortar.interior.size(), 2);
    ASSERT_EQ(mortar.exterior.size(), 2);
    const auto reciprocal = connectivity.faces(mortar.neighbor_cell)[mortar.neighbor_face].mortars;
    const auto match = std::ranges::find_if(reciprocal, [&](const auto& candidate) {
      return candidate.neighbor_cell == 0 && candidate.neighbor_face == 1;
    });
    ASSERT_NE(match, reciprocal.end());
    EXPECT_EQ(match->interior, mortar.exterior);
    EXPECT_EQ(match->exterior, mortar.interior);
  }
  EXPECT_EQ(connectivity.faces(1)[1].mortars.size(), 1);
  EXPECT_EQ(connectivity.faces(3)[3].mortars.size(), 1);
}

TEST(test_dg_connectivity, geometric_matching_rejects_partial_edge_coverage) {
  Mesh mesh{
      Topology({{0, 1, 2, 3}, {4, 5, 6, 7}}, {CellKind::Quadrilateral, CellKind::Quadrilateral}),
      Geometry({0, 0, 1, 0, 1, 2, 0, 2, 1, 0, 2, 0, 2, 1, 1, 1}, 2)};

  EXPECT_THROW(Connectivity(mesh, dg::FaceMatching::Geometric), std::invalid_argument);
}

TEST(test_dg_connectivity, geometric_matching_rejects_cells_on_the_same_side_of_an_edge) {
  Mesh mesh{Topology({{0, 1, 2}, {3, 4, 5}}, {CellKind::Triangle, CellKind::Triangle}),
            Geometry({0, 0, 0, 1, 1, 0.5, 0, 0, 0, 1, 2, 0.5}, 2)};

  EXPECT_THROW(Connectivity(mesh, dg::FaceMatching::Geometric), std::invalid_argument);
}

TEST(test_dg_connectivity, geometric_matching_handles_nested_planar_and_warped_hex_faces) {
  for (const double warp : {0.0, 0.2}) {
    SCOPED_TRACE(warp);
    const auto mesh = nested_hex_mesh(warp);
    const Connectivity connectivity(mesh, dg::FaceMatching::Geometric);
    const auto& large_face = connectivity.faces(0)[3];
    ASSERT_EQ(large_face.mortars.size(), 2);
    for (const auto& mortar : large_face.mortars) {
      EXPECT_TRUE(mortar.neighbor_cell == 1 || mortar.neighbor_cell == 2);
      ASSERT_EQ(mortar.interior.size(), 4);
      ASSERT_EQ(mortar.exterior.size(), 4);
      const auto reciprocal =
          connectivity.faces(mortar.neighbor_cell)[mortar.neighbor_face].mortars;
      ASSERT_EQ(reciprocal.size(), 1);
      EXPECT_EQ(reciprocal[0].interior, mortar.exterior);
      EXPECT_EQ(reciprocal[0].exterior, mortar.interior);
    }
  }
}

TEST(test_dg_connectivity, geometric_matching_handles_coincident_triangle_faces) {
  const auto tetrahedron = get_cell_type(CellKind::Tetrahedron);
  Mesh mesh{Topology({{0, 1, 2, 3}, {4, 5, 6, 7}}, {tetrahedron, tetrahedron}),
            Geometry({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, -1}, 3)};
  const Connectivity connectivity(mesh, dg::FaceMatching::Geometric);

  const auto& first = connectivity.faces(0)[3];
  const auto& second = connectivity.faces(1)[3];
  EXPECT_FALSE(first.exact);
  EXPECT_FALSE(first.is_boundary());
  ASSERT_EQ(first.mortars.size(), 1);
  ASSERT_EQ(second.mortars.size(), 1);
  EXPECT_EQ(first.mortars[0].interior, second.mortars[0].exterior);
  EXPECT_EQ(first.mortars[0].exterior, second.mortars[0].interior);
}

}  // namespace
}  // namespace oiseau
