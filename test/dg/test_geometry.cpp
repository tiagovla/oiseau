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
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/geometry/cell_mapping.hpp"
#include "oiseau/dg/geometry/geometry_utils.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/io/gmsh.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace oiseau {
namespace {

static_assert(!std::is_default_constructible_v<dg::Geometry::CellGeometry>);
static_assert(
    std::is_const_v<
        std::remove_reference_t<decltype(std::declval<dg::Geometry::CellGeometry&>().faces()[0])>>);

dg::detail::Point make_point(std::initializer_list<double> values) {
  dg::detail::Point point = xt::zeros<double>({values.size()});
  std::ranges::copy(values, point.begin());
  return point;
}

TEST(test_dg_geometry, padded_matrix) {
  const dg::detail::Matrix matrix = {{2.0, 1.0}, {1.0, 3.0}};
  const std::array<double, 9> expected = {2.0, 1.0, 0.0, 1.0, 3.0, 0.0, 0.0, 0.0, 0.0};
  EXPECT_EQ(dg::detail::padded_matrix(matrix, 2), expected);
}

TEST(test_dg_geometry, point_array) {
  EXPECT_EQ(dg::detail::point_array(make_point({3.0, 4.0})),
            (std::array<double, 3>{3.0, 4.0, 0.0}));
}

TEST(test_dg_geometry, rebuilt_geometry_uses_current_mesh_coordinates) {
  mesh::Mesh mesh{mesh::Topology({{0, 1, 2}}, {mesh::CellKind::Triangle}),
                  mesh::Geometry({0.0, 0.0, 1.0, 0.0, 0.0, 1.0}, 2)};
  const dg::Geometry original(mesh);
  const auto initial_determinant = original.cell(0).determinant();
  EXPECT_GT(initial_determinant, 0.0);

  mesh.geometry().x_at(1)[0] = 2.0;
  const dg::Geometry updated(mesh);
  EXPECT_DOUBLE_EQ(original.cell(0).determinant(), initial_determinant);
  EXPECT_NEAR(updated.cell(0).determinant(), 2 * initial_determinant, 1e-12);
}

TEST(test_dg_geometry, ref_type_for) {
  using dg::detail::ref_type_for;
  using dg::nodal::RefElementType;
  using mesh::CellKind;
  EXPECT_EQ(ref_type_for(CellKind::Interval), RefElementType::Line);
  EXPECT_EQ(ref_type_for(CellKind::Triangle), RefElementType::Triangle);
  EXPECT_EQ(ref_type_for(CellKind::Quadrilateral), RefElementType::Quadrilateral);
  EXPECT_EQ(ref_type_for(CellKind::Tetrahedron), RefElementType::Tetrahedron);
  EXPECT_EQ(ref_type_for(CellKind::Hexahedron), RefElementType::Hexahedron);
  EXPECT_THROW(ref_type_for(CellKind::Undefined), std::invalid_argument);
}

TEST(test_dg_geometry, is_degenerate) {
  using dg::detail::is_degenerate;
  const dg::detail::Matrix matrix = {{2.0, 1.0}, {1.0, 3.0}};
  const dg::detail::Matrix singular = {{0.0, 0.0}, {0.0, 1.0}};
  EXPECT_FALSE(is_degenerate(matrix, 5.0));
  EXPECT_TRUE(is_degenerate(singular, 0.0));
  EXPECT_TRUE(is_degenerate(matrix, std::numeric_limits<double>::infinity()));
}

TEST(test_dg_geometry, affine_tolerance) {
  const std::vector<dg::detail::Point> points = {make_point({0.0, 0.0}), make_point({1.0, 0.0}),
                                                 make_point({0.0, 1.0})};
  const auto tolerance = dg::detail::affine_tolerance(points, 2);
  EXPECT_GT(tolerance, 0.0);
  EXPECT_TRUE(std::isfinite(tolerance));
}

TEST(test_dg_geometry, physical_vertex) {
  using dg::detail::physical_vertex;
  const mesh::Geometry geometry(std::vector<double>{1.0, 2.0, 0.0, 3.0, 4.0, 0.0}, 3);
  const auto vertex = physical_vertex(geometry, 1, 2);
  EXPECT_DOUBLE_EQ(vertex(0), 3.0);
  EXPECT_DOUBLE_EQ(vertex(1), 4.0);
  EXPECT_THROW(physical_vertex(geometry, 2, 2), std::out_of_range);
  const mesh::Geometry off_plane(std::vector<double>{0.0, 0.0, 1.0}, 3);
  EXPECT_THROW(physical_vertex(off_plane, 0, 2), std::invalid_argument);
  const mesh::Geometry nonfinite(std::vector<double>{std::numeric_limits<double>::infinity(), 0.0},
                                 2);
  EXPECT_THROW(physical_vertex(nonfinite, 0, 2), std::invalid_argument);
}

TEST(test_dg_geometry, independent_vertices) {
  const std::vector<dg::detail::Point> line = {make_point({0.0, 0.0}), make_point({1.0, 3.0}),
                                               make_point({-2.0, 0.0}), make_point({2.0, 0.0})};
  EXPECT_EQ(dg::detail::independent_vertices(line, 1), (std::array<std::size_t, 4>{0, 2, 1, 1}));

  const std::vector<dg::detail::Point> triangle = {make_point({0.0, 0.0}), make_point({1.0, 0.0}),
                                                   make_point({0.0, 1.0})};
  const auto basis = dg::detail::independent_vertices(triangle, 2);
  EXPECT_EQ(basis[0], 0);
  const auto first = triangle[basis[1]] - triangle[basis[0]];
  const auto second = triangle[basis[2]] - triangle[basis[0]];
  EXPECT_GT(std::abs(first(0) * second(1) - first(1) * second(0)),
            std::numeric_limits<double>::epsilon());

  const std::vector<dg::detail::Point> points_3d = {
      make_point({0.0, 0.0, 0.0}), make_point({1.0, 0.0, 0.0}), make_point({0.0, 1.0, 0.0}),
      make_point({0.0, 0.0, 1.0}), make_point({0.0, 0.0, 2.0})};
  const std::array<std::size_t, 4> largest_basis = {0, 1, 2, 4};
  EXPECT_EQ(dg::detail::independent_vertices(points_3d, 3), largest_basis);

  EXPECT_THROW(dg::detail::independent_vertices(
                   {make_point({0.0, 0.0}), make_point({1.0, 0.0}), make_point({2.0, 0.0})}, 2),
               std::logic_error);
}

TEST(test_dg_geometry, triangle_area) {
  using dg::detail::triangle_area;
  const auto a = make_point({1.0, 2.0, 3.0});
  const auto b = make_point({4.0, 2.0, 3.0});
  const auto c = make_point({1.0, 6.0, 6.0});

  EXPECT_DOUBLE_EQ(triangle_area(a, b, c), 7.5);
  EXPECT_DOUBLE_EQ(triangle_area(a, c, b), 7.5);
  EXPECT_DOUBLE_EQ(triangle_area(a, b, make_point({7.0, 2.0, 3.0})), 0.0);
}

TEST(test_dg_geometry, face_measure) {
  using dg::detail::face_measure;
  EXPECT_DOUBLE_EQ(face_measure({make_point({2.0})}, 0), 1.0);
  EXPECT_DOUBLE_EQ(face_measure({make_point({0.0, 0.0}), make_point({3.0, 4.0})}, 1), 5.0);
  EXPECT_DOUBLE_EQ(face_measure({make_point({0.0, 0.0, 0.0}), make_point({2.0, 0.0, 0.0}),
                                 make_point({0.0, 3.0, 0.0})},
                                2),
                   3.0);
  EXPECT_DOUBLE_EQ(face_measure({make_point({0.0, 0.0, 0.0}), make_point({1.0, 0.0, 0.0}),
                                 make_point({1.0, 1.0, 0.0}), make_point({0.0, 1.0, 0.0})},
                                2),
                   1.0);
  EXPECT_THROW(face_measure({}, 3), std::logic_error);
}

TEST(test_dg_geometry, centroid) {
  const std::vector<dg::detail::Point> triangle = {
      make_point({0.0, 0.0, 0.0}), make_point({2.0, 0.0, 0.0}), make_point({0.0, 3.0, 0.0})};
  const auto center = dg::detail::centroid(triangle);
  EXPECT_DOUBLE_EQ(center(0), 2.0 / 3.0);
  EXPECT_DOUBLE_EQ(center(1), 1.0);
  EXPECT_DOUBLE_EQ(center(2), 0.0);
}

TEST(test_dg_geometry, face_normal) {
  using dg::detail::face_normal;
  const auto normal_1d = face_normal({make_point({1.0})}, make_point({0.0}), 1);
  EXPECT_DOUBLE_EQ(normal_1d(0), 1.0);
  const auto normal_2d =
      face_normal({make_point({0.0, 0.0}), make_point({2.0, 0.0})}, make_point({1.0, -1.0}), 2);
  EXPECT_DOUBLE_EQ(normal_2d(0), 0.0);
  EXPECT_DOUBLE_EQ(normal_2d(1), 1.0);
  const auto normal_3d = face_normal(
      {make_point({0.0, 0.0, 0.0}), make_point({2.0, 0.0, 0.0}), make_point({0.0, 3.0, 0.0})},
      make_point({0.0, 0.0, -1.0}), 3);
  EXPECT_DOUBLE_EQ(normal_3d(0), 0.0);
  EXPECT_DOUBLE_EQ(normal_3d(1), 0.0);
  EXPECT_DOUBLE_EQ(normal_3d(2), 1.0);
  EXPECT_THROW(
      face_normal({make_point({0.0, 0.0}), make_point({0.0, 0.0})}, make_point({0.0, -1.0}), 2),
      std::invalid_argument);
}

TEST(test_dg_geometry, intervals_have_signed_jacobians_and_outward_endpoint_normals) {
  const std::string mesh_text = R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 3 1 3
1 0 0 3
1
2
3
2 0 0
6 0 0
10 0 0
$EndNodes
$Elements
1 2 1 2
1 0 1 2
1 1 2
2 3 2
$EndElements)";
  const auto mesh = io::gmsh_read_from_string(mesh_text);
  const dg::Geometry geometry(mesh);

  for (std::size_t cell_index = 0; cell_index < 2; ++cell_index) {
    SCOPED_TRACE(cell_index);
    ASSERT_TRUE(geometry.has_cell(cell_index));
    const auto& cell = geometry.cell(cell_index);
    const auto orientation = cell_index == 0 ? 1.0 : -1.0;
    EXPECT_EQ(cell.dimension(), 1);
    EXPECT_NEAR(cell.jacobian()[0], 2.0 * orientation, 1e-12);
    EXPECT_NEAR(cell.inverse_jacobian()[0], 0.5 * orientation, 1e-12);
    for (std::size_t i = 1; i < cell.jacobian().size(); ++i) {
      EXPECT_DOUBLE_EQ(cell.jacobian()[i], 0.0);
      EXPECT_DOUBLE_EQ(cell.inverse_jacobian()[i], 0.0);
    }
    EXPECT_NEAR(cell.determinant(), 2.0 * orientation, 1e-12);
    ASSERT_EQ(cell.faces().size(), 2);
    for (std::size_t face_index = 0; face_index < 2; ++face_index) {
      const auto& face = cell.faces()[face_index];
      EXPECT_NEAR(face.outward_normal[0], (face_index == 0 ? -1.0 : 1.0) * orientation, 1e-12);
      EXPECT_DOUBLE_EQ(face.outward_normal[1], 0.0);
      EXPECT_DOUBLE_EQ(face.outward_normal[2], 0.0);
      EXPECT_DOUBLE_EQ(face.measure, 1.0);
      EXPECT_DOUBLE_EQ(face.surface_jacobian, 1.0);
    }
  }
}

TEST(test_dg_geometry, skew_triangle_has_padded_jacobians_and_outward_normals) {
  const std::string mesh_text = R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 3 1 3
2 0 0 3
1
2
3
0 0 0
2 1 0
1 3 0
$EndNodes
$Elements
1 1 1 1
2 0 2 1
1 1 2 3
$EndElements)";
  const auto mesh = io::gmsh_read_from_string(mesh_text);
  const dg::Geometry geometry(mesh);

  ASSERT_TRUE(geometry.has_cell(0));
  const auto& cell = geometry.cell(0);
  EXPECT_EQ(cell.dimension(), 2);
  const std::array<double, 9> expected_jacobian = {1.0, 0.5, 0.0, 0.5, 1.5, 0.0, 0.0, 0.0, 0.0};
  const std::array<double, 9> expected_inverse = {1.2, -0.4, 0.0, -0.4, 0.8, 0.0, 0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < 9; ++i) {
    EXPECT_NEAR(cell.jacobian()[i], expected_jacobian[i], 1e-12);
    EXPECT_NEAR(cell.inverse_jacobian()[i], expected_inverse[i], 1e-12);
  }
  EXPECT_NEAR(cell.determinant(), 1.25, 1e-12);

  const double inverse_sqrt_five = 1.0 / std::sqrt(5.0);
  const double inverse_sqrt_ten = 1.0 / std::sqrt(10.0);
  const std::array<std::array<double, 3>, 3> expected_normals = {
      std::array<double, 3>{2.0 * inverse_sqrt_five, inverse_sqrt_five, 0.0},
      std::array<double, 3>{-3.0 * inverse_sqrt_ten, inverse_sqrt_ten, 0.0},
      std::array<double, 3>{inverse_sqrt_five, -2.0 * inverse_sqrt_five, 0.0},
  };
  ASSERT_EQ(cell.faces().size(), expected_normals.size());
  for (std::size_t face = 0; face < cell.faces().size(); ++face) {
    for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
      EXPECT_NEAR(cell.faces()[face].outward_normal[coordinate], expected_normals[face][coordinate],
                  1e-12);
    }
  }
}

TEST(test_dg_geometry, quadrilaterals_of_the_same_type_keep_their_own_geometry) {
  const auto mesh = io::gmsh_read_from_string(R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 8 1 8
2 0 0 8
1
2
3
4
5
6
7
8
0 0 0
4 0 0
4 2 0
0 2 0
10 0 0
12 1 0
13 5 0
11 4 0
$EndNodes
$Elements
1 2 1 2
2 0 3 2
1 1 2 3 4
2 5 6 7 8
$EndElements)");
  const dg::Geometry geometry(mesh);
  const auto& rectangle = geometry.cell(0);
  const auto& skew = geometry.cell(1);

  // The quadrilateral reference nodes vary in the second coordinate first.
  EXPECT_NEAR(rectangle.jacobian()[1], 2.0, 1e-12);
  EXPECT_NEAR(rectangle.jacobian()[3], 1.0, 1e-12);
  EXPECT_NEAR(skew.jacobian()[0], 0.5, 1e-12);
  EXPECT_NEAR(skew.jacobian()[1], 1.0, 1e-12);
  EXPECT_NEAR(skew.jacobian()[3], 2.0, 1e-12);
  EXPECT_NEAR(skew.jacobian()[4], 0.5, 1e-12);

  ASSERT_EQ(rectangle.faces().size(), 4);
  ASSERT_EQ(skew.faces().size(), 4);
  for (std::size_t face = 0; face < 4; ++face) {
    const bool along_first_mesh_edge = face % 2 == 0;
    EXPECT_NEAR(rectangle.faces()[face].surface_jacobian, along_first_mesh_edge ? 2.0 : 1.0, 1e-12);
    EXPECT_NEAR(skew.faces()[face].surface_jacobian,
                0.5 * std::sqrt(along_first_mesh_edge ? 5.0 : 17.0), 1e-12);
  }
}

TEST(test_dg_geometry, rejects_degenerate_cells_and_maps_a_trapezoid) {
  const mesh::Mesh degenerate{
      mesh::Topology({{0, 1, 2}}, {mesh::get_cell_type(mesh::CellKind::Triangle)}),
      mesh::Geometry({0.0, 0.0, 1.0, 0.0, 2.0, 0.0}, 2)};
  EXPECT_THROW(dg::Geometry{degenerate}, std::invalid_argument);

  const mesh::Mesh non_affine{
      mesh::Topology({{0, 1, 2, 3}}, {mesh::get_cell_type(mesh::CellKind::Quadrilateral)}),
      mesh::Geometry({0.0, 0.0, 2.0, 0.0, 1.0, 1.0, 0.0, 1.0}, 2)};
  const dg::Geometry geometry(non_affine);
  const auto& cell = geometry.cell(0);
  EXPECT_FALSE(cell.is_affine());
  const auto center = cell.evaluate({0.0, 0.0, 0.0});
  EXPECT_NEAR(center.point[0], 0.75, 1e-12);
  EXPECT_NEAR(center.point[1], 0.5, 1e-12);
  EXPECT_NEAR(center.determinant, -0.375, 1e-12);
  EXPECT_DOUBLE_EQ(center.determinant, cell.determinant());
  EXPECT_DOUBLE_EQ(center.jacobian[0], cell.jacobian()[0]);
  EXPECT_DOUBLE_EQ(center.jacobian[1], cell.jacobian()[1]);
  EXPECT_DOUBLE_EQ(center.jacobian[3], cell.jacobian()[3]);
  EXPECT_DOUBLE_EQ(center.jacobian[4], cell.jacobian()[4]);
  EXPECT_NEAR(cell.evaluate({-1.0, -1.0, 0.0}).point[0], 0.0, 1e-12);
  EXPECT_NEAR(cell.evaluate({-1.0, -1.0, 0.0}).point[1], 0.0, 1e-12);
  EXPECT_NEAR(cell.evaluate({-1.0, 1.0, 0.0}).point[0], 2.0, 1e-12);
  EXPECT_NEAR(cell.evaluate({1.0, 1.0, 0.0}).point[0], 1.0, 1e-12);
}

TEST(test_dg_geometry, warped_hex_maps_points_and_integrates_warped_face_area) {
  constexpr double warp = 0.25;
  std::vector<double> coordinates;
  for (const auto& vertex : std::array<std::array<double, 3>, 8>{
           std::array{-1.0, -1.0, -1.0}, std::array{1.0, -1.0, -1.0}, std::array{1.0, 1.0, -1.0},
           std::array{-1.0, 1.0, -1.0}, std::array{-1.0, -1.0, 1.0}, std::array{1.0, -1.0, 1.0},
           std::array{1.0, 1.0, 1.0}, std::array{-1.0, 1.0, 1.0}}) {
    coordinates.insert(coordinates.end(),
                       {vertex[0], vertex[1], vertex[2] + warp * vertex[0] * vertex[1]});
  }
  const mesh::Mesh mesh{
      mesh::Topology({{0, 1, 2, 3, 4, 5, 6, 7}}, {mesh::get_cell_type(mesh::CellKind::Hexahedron)}),
      mesh::Geometry(std::move(coordinates), 3)};
  const dg::Geometry geometry(mesh);
  const auto& cell = geometry.cell(0);

  EXPECT_FALSE(cell.is_affine());
  const auto mapped = cell.evaluate({0.0, 0.25, 0.5});
  EXPECT_NEAR(mapped.point[0], 0.5, 1e-12);
  EXPECT_NEAR(mapped.point[1], 0.25, 1e-12);
  EXPECT_NEAR(mapped.point[2], 0.03125, 1e-12);
  EXPECT_NEAR(mapped.determinant, -1.0, 1e-12);
  EXPECT_DOUBLE_EQ(cell.determinant(), mapped.determinant);
  EXPECT_NEAR(cell.faces()[1].measure, 4.082158007892812, 1e-11);
  EXPECT_NEAR(cell.faces()[1].outward_normal[0], 0.0, 1e-12);
  EXPECT_NEAR(cell.faces()[1].outward_normal[1], 0.0, 1e-12);
  EXPECT_NEAR(cell.faces()[1].outward_normal[2], 1.0, 1e-12);
}

TEST(test_dg_geometry, rejects_folded_tensor_cells_and_accepts_reversed_quad) {
  const mesh::Mesh folded_quad{
      mesh::Topology({{0, 1, 2, 3}}, {mesh::get_cell_type(mesh::CellKind::Quadrilateral)}),
      mesh::Geometry({0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0}, 2)};
  EXPECT_THROW(dg::Geometry{folded_quad}, std::invalid_argument);

  const mesh::Mesh reversed_quad{
      mesh::Topology({{0, 3, 2, 1}}, {mesh::get_cell_type(mesh::CellKind::Quadrilateral)}),
      mesh::Geometry({0.0, 0.0, 2.0, 0.0, 1.0, 1.0, 0.0, 1.0}, 2)};
  const dg::Geometry reversed_geometry(reversed_quad);
  EXPECT_GT(reversed_geometry.cell(0).determinant(), 0.0);
  EXPECT_NEAR(reversed_geometry.cell(0).evaluate({0.0, 0.0, 0.0}).determinant,
              reversed_geometry.cell(0).determinant(), 1e-12);
}

TEST(test_dg_geometry, detects_hex_fold_between_sample_planes) {
  // Up to orientation, det J = (x - 0.25)^2 - 0.1 * shear. Both cases have
  // positive values on x = -1, 0, 1. Only the first changes sign near x = 0.25.
  for (double shear : {0.1, -0.1}) {
    std::vector<double> coordinates;
    for (const auto& [x, y, z] : std::array<std::array<double, 3>, 8>{{{-1, -1, -1},
                                                                       {1, -1, -1},
                                                                       {1, 1, -1},
                                                                       {-1, 1, -1},
                                                                       {-1, -1, 1},
                                                                       {1, -1, 1},
                                                                       {1, 1, 1},
                                                                       {-1, 1, 1}}}) {
      coordinates.insert(coordinates.end(),
                         {x, (x - 0.25) * y + shear * z, (x - 0.25) * z + 0.1 * y});
    }
    const mesh::Mesh mesh{mesh::Topology({{0, 1, 2, 3, 4, 5, 6, 7}}, {mesh::CellKind::Hexahedron}),
                          mesh::Geometry(std::move(coordinates), 3)};
    if (shear > 0) {
      EXPECT_THROW(dg::Geometry{mesh}, std::invalid_argument);
    } else {
      EXPECT_NO_THROW(dg::Geometry{mesh});
    }
  }
}

TEST(test_dg_geometry, one_tetrahedron_has_outward_face_normals) {
  const std::string mesh_text = R"($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 4 1 4
3 0 0 4
1
2
3
4
0 0 0
1 0 0
0 1 0
0 0 1
$EndNodes
$Elements
1 1 1 1
3 0 4 1
1 1 2 3 4
$EndElements)";
  const auto mesh = io::gmsh_read_from_string(mesh_text);
  const dg::Geometry geometry(mesh);

  ASSERT_TRUE(geometry.has_cell(0));
  const auto& cell = geometry.cell(0);
  ASSERT_EQ(cell.faces().size(), 4);

  const double inverse_sqrt_three = 1.0 / std::sqrt(3.0);
  const std::array<std::array<double, 3>, 4> expected_normals = {
      std::array<double, 3>{inverse_sqrt_three, inverse_sqrt_three, inverse_sqrt_three},
      std::array<double, 3>{-1.0, 0.0, 0.0},
      std::array<double, 3>{0.0, -1.0, 0.0},
      std::array<double, 3>{0.0, 0.0, -1.0},
  };
  const std::array<double, 4> expected_measures = {
      std::sqrt(3.0) / 2.0,
      0.5,
      0.5,
      0.5,
  };

  for (std::size_t face_index = 0; face_index < cell.faces().size(); ++face_index) {
    const auto& face = cell.faces()[face_index];
    EXPECT_NEAR(face.measure, expected_measures[face_index], 1e-12);
    EXPECT_GT(face.surface_jacobian, 0.0);
    for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
      EXPECT_NEAR(face.outward_normal[coordinate], expected_normals[face_index][coordinate], 1e-12);
    }
  }
}

}  // namespace
}  // namespace oiseau
