// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/geometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/core/xmath.hpp>
#include <xtensor/generators/xbuilder.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/geometry/cell_mapping.hpp"
#include "oiseau/dg/geometry/face_mapping.hpp"
#include "oiseau/dg/geometry/geometry_utils.hpp"
#include "oiseau/dg/integration/quadrature.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/utils/integration.hpp"
#include "oiseau/utils/logging.hpp"
#include "xtensor/containers/xadapt.hpp"

namespace oiseau::dg {
namespace {

using detail::Matrix;
using detail::Point;

Matrix edge_matrix(const std::vector<Point>& points, const std::array<std::size_t, 4>& basis,
                   std::size_t dimension) {
  Matrix edges = xt::zeros<double>({dimension, dimension});
  for (std::size_t column = 0; column < dimension; ++column) {
    const auto edge = points[basis[column + 1]] - points[basis[0]];
    xt::view(edges, xt::all(), column) = xt::view(edge, xt::range(0, dimension));
  }
  return edges;
}

struct VertexBasis {
  std::array<std::size_t, 4> indices{};
  double determinant = 0.0;
};

void consider_basis_completions(const std::vector<Point>& points, std::size_t dimension,
                                std::size_t first, std::size_t second, VertexBasis& best) {
  const auto third_start = dimension > 2 ? second + 1 : 1;
  const auto third_end = dimension > 2 ? points.size() : 2;
  for (auto third = third_start; third < third_end; ++third) {
    const std::array<std::size_t, 4> indices = {0, first, second, third};
    const auto determinant = std::abs(xt::linalg::det(edge_matrix(points, indices, dimension)));
    if (determinant > best.determinant) {
      best = {.indices = indices, .determinant = determinant};
    }
  }
}

}  // namespace

namespace detail {

double triangle_area(const Point& a, const Point& b, const Point& c) {
  return xt::linalg::norm(xt::linalg::cross(b - a, c - a), 2) / 2.0;
}

std::array<double, 9> padded_matrix(const Matrix& matrix, std::size_t dimension) {
  std::array<double, 9> output{};
  auto padded = xt::adapt(output, std::array<std::size_t, 2>{3, 3});
  xt::view(padded, xt::range(0, dimension), xt::range(0, dimension)) = matrix;
  return output;
}

std::array<double, 3> point_array(const Point& point) {
  std::array<double, 3> output{};
  std::ranges::copy(std::views::take(point, 3), output.begin());
  return output;
}

bool is_degenerate(const Matrix& matrix, double determinant) {
  const auto scale = xt::amax(xt::abs(matrix))();
  if (!std::isfinite(determinant) || !std::isfinite(scale) || scale == 0.0) return true;
  const auto relative_threshold =
      100.0 * std::numeric_limits<double>::epsilon() * std::pow(scale, matrix.shape()[0]);
  return std::abs(determinant) <= relative_threshold;
}

double affine_tolerance(const std::vector<Point>& points, std::size_t dimension) {
  double coordinate_scale = 0.0;
  double cell_diameter = 0.0;

  for (auto point = points.cbegin(); point != points.cend(); ++point) {
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      coordinate_scale = std::max(coordinate_scale, std::abs((*point)(coordinate)));
    }
    cell_diameter =
        std::accumulate(std::next(point), points.cend(), cell_diameter,
                        [point](double diameter, const Point& other) {
                          return std::max(diameter, xt::linalg::norm(*point - other, 2));
                        });
  }

  constexpr double factor = 100.0 * std::numeric_limits<double>::epsilon();
  return factor * std::max(coordinate_scale, cell_diameter);
}

Point physical_vertex(const mesh::Geometry& geometry, std::size_t vertex, std::size_t dimension) {
  const auto coordinates = geometry.x();
  if (vertex >= coordinates.size() / geometry.dim()) {
    throw std::out_of_range("Cell references a vertex outside the mesh geometry");
  }

  Point point = xt::zeros<double>({dimension});
  for (std::size_t physical_axis = 0; physical_axis < dimension; ++physical_axis) {
    point(physical_axis) = coordinates[vertex * geometry.dim() + physical_axis];
    if (!std::isfinite(point(physical_axis))) {
      throw std::invalid_argument("Mesh coordinates must be finite");
    }
  }
  for (std::size_t physical_axis = dimension; physical_axis < geometry.dim(); ++physical_axis) {
    const auto value = coordinates[vertex * geometry.dim() + physical_axis];
    if (!std::isfinite(value)) throw std::invalid_argument("Mesh coordinates must be finite");
    if (value != 0.0) {
      throw std::invalid_argument("Geometry supports coordinates in the mesh dimensions only");
    }
  }
  return point;
}

std::array<std::size_t, 4> independent_vertices(const std::vector<Point>& reference_points,
                                                std::size_t dimension) {
  VertexBasis best;
  const auto second_end = dimension > 1 ? reference_points.size() : 2;
  for (std::size_t first = 1; first < reference_points.size(); ++first) {
    const auto second_start = dimension > 1 ? first + 1 : 1;
    for (auto second = second_start; second < second_end; ++second) {
      consider_basis_completions(reference_points, dimension, first, second, best);
    }
  }
  if (best.determinant <= std::numeric_limits<double>::epsilon()) {
    throw std::logic_error("Reference element has degenerate vertices");
  }
  return best.indices;
}

double face_measure(const std::vector<Point>& vertices, std::size_t face_dimension) {
  switch (face_dimension) {
  case 0:
    // A point face has measure 1 by convention.
    return 1.0;
  case 1:
    return xt::linalg::norm(vertices[1] - vertices[0], 2);
  case 2:
    if (vertices.size() == 3) {
      return triangle_area(vertices[0], vertices[1], vertices[2]);
    }
    return triangle_area(vertices[0], vertices[1], vertices[2]) +
           triangle_area(vertices[0], vertices[2], vertices[3]);
  default:
    throw std::logic_error("Unsupported face dimension");
  }
}

Point centroid(const std::vector<Point>& vertices) {
  Point output = xt::zeros<double>({vertices.front().size()});
  output = std::ranges::fold_left(vertices, std::move(output), [](Point sum, const Point& vertex) {
    sum += vertex;
    return sum;
  });
  output /= static_cast<double>(vertices.size());
  return output;
}

Point face_normal(const std::vector<Point>& vertices, const Point& cell_centroid,
                  std::size_t dimension) {
  Point normal = xt::zeros<double>({dimension});
  const auto face_centroid = centroid(vertices);
  if (dimension == 1) {
    normal = face_centroid - cell_centroid;
  } else if (dimension == 2) {
    const auto edge = vertices[1] - vertices[0];
    normal(0) = edge(1);
    normal(1) = -edge(0);
  } else {
    normal = xt::linalg::cross(vertices[1] - vertices[0], vertices[2] - vertices[0]);
  }

  const auto length = xt::linalg::norm(normal, 2);
  if (!std::isfinite(length) || length == 0.0) {
    throw std::invalid_argument("A cell face must have nonzero measure");
  }
  normal /= length;
  if (xt::linalg::vdot(normal, face_centroid - cell_centroid) < 0.0) {
    normal *= -1.0;
  }
  return normal;
}

}  // namespace detail

using namespace detail;

namespace {

struct ReferenceFaceGeometry {
  std::vector<std::size_t> vertices;
  double measure = 0.0;
};

struct ReferenceCellGeometry {
  // Points, basis indices, and face indices all use mesh-local vertex order.
  std::vector<Point> points;
  std::array<std::size_t, 4> basis_vertices{};
  Matrix inverse_edges;
  std::vector<ReferenceFaceGeometry> faces;
};

std::vector<ReferenceFaceGeometry> make_reference_faces(mesh::CellType cell_type,
                                                        const std::vector<Point>& points,
                                                        std::size_t face_dimension) {
  const auto local_faces = cell_type->get_entity_vertices(static_cast<int>(face_dimension));
  std::vector<ReferenceFaceGeometry> faces;
  faces.reserve(local_faces.size());
  for (const auto& local_face : local_faces) {
    std::vector<std::size_t> face_vertices;
    std::vector<Point> face_points;
    face_vertices.reserve(local_face.size());
    face_points.reserve(local_face.size());
    for (const auto vertex : local_face) {
      if (vertex < 0 || std::cmp_greater_equal(vertex, points.size())) {
        throw std::logic_error("Cell face references an invalid local vertex");
      }
      const auto index = static_cast<std::size_t>(vertex);
      face_vertices.push_back(index);
      face_points.push_back(points[index]);
    }
    const auto measure = face_measure(face_points, face_dimension);
    if (!std::isfinite(measure) || measure <= 0.0) {
      throw std::logic_error("Reference face has zero measure");
    }
    faces.push_back({.vertices = std::move(face_vertices), .measure = measure});
  }
  return faces;
}

ReferenceCellGeometry make_reference_geometry(mesh::CellType cell_type, std::size_t vertex_count,
                                              std::size_t dimension) {
  const auto corners = reference_corners(cell_type);
  if (corners.size() != vertex_count) {
    throw std::invalid_argument("Cell connectivity does not match its cell type");
  }
  std::vector<Point> reference_points;
  for (const auto& corner : corners) {
    auto& point = reference_points.emplace_back(Point::from_shape({dimension}));
    std::copy_n(corner.begin(), dimension, point.begin());
  }

  auto basis = independent_vertices(reference_points, dimension);
  const auto edges = edge_matrix(reference_points, basis, dimension);
  if (is_degenerate(edges, xt::linalg::det(edges))) {
    throw std::logic_error("Reference element has degenerate vertices");
  }
  ReferenceCellGeometry reference{
      .points = std::move(reference_points),
      .basis_vertices = basis,
      .inverse_edges = xt::linalg::inv(edges),
      .faces = {},
  };
  reference.faces = make_reference_faces(cell_type, reference.points, dimension - 1);
  return reference;
}

std::size_t validated_mesh_dimension(const mesh::Topology& topology,
                                     const mesh::Geometry& geometry) {
  const auto dimension = static_cast<std::size_t>(topology.dimension());
  if (dimension < 1 || dimension > 3) {
    throw std::invalid_argument("Geometry supports meshes with dimensions 1 through 3");
  }
  if (geometry.dim() < dimension || geometry.x().size() % geometry.dim() != 0) {
    throw std::invalid_argument("Mesh coordinate data is inconsistent with its dimension");
  }
  if (topology.cell_types().size() != topology.conn().size()) {
    throw std::invalid_argument("Mesh cell types and connectivity counts must match");
  }
  return dimension;
}

bool is_simplex(mesh::CellKind kind) {
  return kind == mesh::CellKind::Triangle || kind == mesh::CellKind::Tetrahedron;
}

// Product of equispaced Lagrange factors. A simplex has one barycentric
// coordinate per corner. Each tensor axis has its own pair of coordinates.
struct PolynomialEvaluation {
  using Evaluation = Geometry::CellGeometry::Evaluation;

  PolynomialEvaluation(const Geometry::CellGeometry& cell, std::span<const FacePoint> nodes,
                       const FacePoint& reference)
      : m_nodes(nodes),
        dim(cell.dimension()),
        order(cell.order()),
        simplex(is_simplex(cell.kind())),
        jacobian(xt::zeros<double>({dim, dim})) {
    for (std::size_t d = 0; d < dim; ++d) unit[d] = (1 + reference[d]) * 0.5;
  }

  void add_node(const std::array<unsigned, 3>& index, std::size_t node) {
    double weight = 1.0;
    FacePoint gradient{};
    // Differentiate each factor before multiplying, including at interpolation nodes.
    const auto multiply = [&](double lambda, unsigned exponent, const FacePoint& direction) {
      for (unsigned n = 0; n < exponent; ++n) {
        const double factor = (order * lambda - n) / (n + 1);
        for (std::size_t d = 0; d < dim; ++d) {
          gradient[d] = gradient[d] * factor + weight * direction[d] * order / (n + 1);
        }
        weight *= factor;
      }
    };
    for (std::size_t axis = 0; axis < dim; ++axis) {
      // DG tensor nodes vary fastest in the last coordinate.
      const auto d = simplex ? axis : dim - 1 - axis;
      FacePoint direction{};
      direction[d] = 0.5;
      multiply(unit[d], index[axis], direction);
      if (!simplex) {
        direction[d] = -0.5;
        multiply(1 - unit[d], order - index[axis], direction);
      }
    }
    if (simplex) {
      multiply(1 - unit[0] - unit[1] - unit[2], order - index[0] - index[1] - index[2],
               {-0.5, -0.5, -0.5});
    }
    for (std::size_t d = 0; d < dim; ++d) {
      const auto offset = m_nodes[node][d] - m_nodes.front()[d];
      result.point[d] += weight * offset;
      for (std::size_t a = 0; a < dim; ++a) jacobian(d, a) += gradient[a] * offset;
    }
  }

  Evaluation finish() {
    for (std::size_t d = 0; d < dim; ++d) result.point[d] += m_nodes.front()[d];
    result.determinant = xt::linalg::det(jacobian);
    if (is_degenerate(jacobian, result.determinant)) {
      throw std::invalid_argument("Degenerate cell mapping");
    }
    result.jacobian = padded_matrix(jacobian, dim);
    result.inverse_jacobian = padded_matrix(xt::linalg::inv(jacobian), dim);
    return result;
  }

  std::span<const FacePoint> m_nodes;
  std::size_t dim;
  unsigned order;
  bool simplex;
  FacePoint unit{};
  Evaluation result;
  Matrix jacobian;
};

Geometry::CellGeometry::Evaluation evaluate_polynomial(const Geometry::CellGeometry& cell,
                                                       std::span<const FacePoint> nodes,
                                                       const FacePoint& reference) {
  PolynomialEvaluation evaluation(cell, nodes, reference);
  const auto dim = evaluation.dim;
  const auto order = evaluation.order;
  const auto simplex = evaluation.simplex;
  std::size_t node = 0;
  for (unsigned k = 0; k <= (dim == 3 ? order : 0); ++k) {
    for (unsigned j = 0; j <= (dim < 2 ? 0 : simplex ? order - k : order); ++j) {
      for (unsigned i = 0; i <= (simplex ? order - j - k : order); ++i, ++node) {
        evaluation.add_node({i, j, k}, node);
      }
    }
  }
  return evaluation.finish();
}

// The determinant has degree d*g-1 per tensor axis, or total degree d*(g-1)
// on a simplex. The collapsed cube parameterization preserves the latter bound
// per axis. Bound its range by the Bernstein coefficients on each box.
class MappingValidator {
 public:
  explicit MappingValidator(const Geometry::CellGeometry& cell)
      : m_cell(cell),
        m_dim(cell.dimension()),
        m_simplex(is_simplex(cell.kind())),
        m_degree(m_simplex ? m_dim * (cell.order() - 1) : m_dim * cell.order() - 1),
        m_n(m_degree + 1),
        m_count(m_dim == 3   ? m_n * m_n * m_n
                : m_dim == 2 ? m_n * m_n
                             : m_n),
        m_sign(std::copysign(1.0, cell.determinant())),
        m_inverse(bernstein_inverse()) {}

  void validate() const { check({}, {1, 1, 1}, 0); }

 private:
  struct Samples {
    std::vector<double> coefficients;
    double scale = 0.0;
  };

  Matrix bernstein_inverse() const {
    Matrix basis = Matrix::from_shape({m_n, m_n});
    for (std::size_t i = 0; i < m_n; ++i) {
      const double t = static_cast<double>(i) / m_degree;
      double binomial = 1.0;
      for (std::size_t j = 0; j < m_n; ++j) {
        basis(i, j) = binomial * std::pow(t, j) * std::pow(1 - t, m_degree - j);
        binomial *= static_cast<double>(m_degree - j) / (j + 1);
      }
    }
    return xt::linalg::inv(basis);
  }

  Samples sample_determinant(const FacePoint& low, const FacePoint& high) const {
    Samples samples{.coefficients = std::vector<double>(m_count)};
    for (std::size_t i = 0; i < m_count; ++i) {
      auto index = i;
      double remaining = 1;
      FacePoint point{};
      for (std::size_t d = 0; d < m_dim; ++d) {
        const double t = std::lerp(low[d], high[d], static_cast<double>(index % m_n) / m_degree);
        point[d] = 2 * remaining * t - 1;
        if (m_simplex) remaining *= 1 - t;
        index /= m_n;
      }
      const auto metrics = m_cell.evaluate(point);
      samples.coefficients[i] = m_sign * metrics.determinant;
      if (samples.coefficients[i] <= 0) throw std::invalid_argument("Folded cell mapping");
      samples.scale = std::accumulate(
          metrics.jacobian.begin(), metrics.jacobian.end(), samples.scale,
          [](double current, double entry) { return std::max(current, std::abs(entry)); });
    }
    return samples;
  }

  void convert_to_bernstein(std::vector<double>& coefficients) const {
    std::vector<double> line(m_n);
    for (std::size_t stride = 1; stride < m_count; stride *= m_n) {
      for (std::size_t base = 0; base < m_count; ++base) {
        if ((base / stride) % m_n != 0) continue;
        for (std::size_t j = 0; j < m_n; ++j) line[j] = coefficients[base + j * stride];
        for (std::size_t i = 0; i < m_n; ++i) {
          coefficients[base + i * stride] =
              std::inner_product(line.begin(), line.end(), m_inverse.data() + i * m_n, 0.0);
        }
      }
    }
  }

  void check(const FacePoint& low, const FacePoint& high, unsigned depth) const {
    auto samples = sample_determinant(low, high);
    convert_to_bernstein(samples.coefficients);
    if (std::ranges::min(samples.coefficients) >
        100 * std::numeric_limits<double>::epsilon() * std::pow(samples.scale, m_dim)) {
      return;
    }
    // Conservatively reject cells whose sign remains unresolved after subdivision.
    if (depth == 12) throw std::invalid_argument("Cannot certify cell Jacobian sign");
    const auto axis = depth % m_dim;
    auto left_high = high, right_low = low;
    left_high[axis] = right_low[axis] = std::midpoint(low[axis], high[axis]);
    check(low, left_high, depth + 1);
    check(right_low, high, depth + 1);
  }

  const Geometry::CellGeometry& m_cell;
  std::size_t m_dim;
  bool m_simplex;
  std::size_t m_degree;
  std::size_t m_n;
  std::size_t m_count;
  double m_sign;
  Matrix m_inverse;
};

void validate_mapping(const Geometry::CellGeometry& cell) { MappingValidator(cell).validate(); }

bool is_affine_mapping(const ReferenceCellGeometry& reference, const std::vector<Point>& nodes,
                       const auto& jacobian, double tolerance) {
  const auto anchor = reference.basis_vertices[0];
  for (std::size_t vertex = 0; vertex < nodes.size(); ++vertex) {
    const auto reference_offset = reference.points[vertex] - reference.points[anchor];
    const auto expected = xt::linalg::dot(jacobian, reference_offset);
    const auto actual = nodes[vertex] - nodes[anchor];
    if (xt::linalg::norm(expected - actual, 2) > tolerance) return false;
  }
  return true;
}

}  // namespace

/// Build physical cell mappings from mesh geometry.
struct Geometry::Builder {
  /// Populate face geometry for an affine cell.
  static void set_affine_faces(CellGeometry& cell, const ReferenceCellGeometry& reference,
                               const std::vector<Point>& physical_nodes, std::size_t dimension) {
    const auto cell_centroid = centroid(physical_nodes);
    for (const auto& reference_face : reference.faces) {
      std::vector<Point> physical_face;
      physical_face.reserve(reference_face.vertices.size());
      std::ranges::transform(
          reference_face.vertices, std::back_inserter(physical_face),
          [&physical_nodes](std::size_t vertex) -> const Point& { return physical_nodes[vertex]; });
      const auto measure = face_measure(physical_face, dimension - 1);
      if (!std::isfinite(measure) || measure <= 0.0) {
        throw std::invalid_argument("A cell face must have finite, nonzero measure");
      }
      const auto normal = point_array(face_normal(physical_face, cell_centroid, dimension));
      cell.m_faces.push_back({.outward_normal = normal,
                              .measure = measure,
                              .surface_jacobian = measure / reference_face.measure});
    }
  }

  /// Populate face geometry for a curved cell.
  static void set_curved_faces(CellGeometry& cell, const ReferenceCellGeometry& reference) {
    constexpr std::array kinds{mesh::CellKind::Point, mesh::CellKind::Interval,
                               mesh::CellKind::Triangle, mesh::CellKind::Quadrilateral};
    for (const auto& face : reference.faces) {
      std::vector<FacePoint> vertices;
      std::ranges::transform(face.vertices, std::back_inserter(vertices),
                             [&](auto i) { return point_array(reference.points[i]); });
      const auto rule =
          make_face_quadrature(kinds.at(vertices.size() - 1), std::max(7U, 2 * cell.m_order));
      double measure = 0;
      for (std::size_t q = 0; q < rule.weights.size(); ++q) {
        const auto sample =
            cell.face_sample(vertices, face_coordinates(vertices.size(), rule.nodes, q));
        measure += rule.weights(q) * sample.measure;
      }
      const auto mid = vertices.size() == 3 ? std::array{-1.0 / 3, -1.0 / 3} : std::array{0.0, 0.0};
      cell.m_faces.push_back({.outward_normal = cell.face_sample(vertices, mid).normal,
                              .measure = measure,
                              .surface_jacobian = measure / face.measure});
    }
  }

  /// Construct the mapping for one mesh cell.
  static CellGeometry make_cell_geometry(const mesh::Geometry& geometry,
                                         const std::vector<std::size_t>& mesh_vertices,
                                         const ReferenceCellGeometry& reference,
                                         std::size_t dimension, std::size_t cell_index) {
    if (mesh_vertices.size() != reference.points.size()) {
      throw std::invalid_argument("Cell connectivity does not match its cell type");
    }

    std::vector<Point> physical_nodes;
    physical_nodes.reserve(mesh_vertices.size());
    std::ranges::transform(mesh_vertices, std::back_inserter(physical_nodes),
                           [&geometry, dimension](std::size_t vertex) {
                             return physical_vertex(geometry, vertex, dimension);
                           });
    const auto physical_edges = edge_matrix(physical_nodes, reference.basis_vertices, dimension);
    const auto jacobian = xt::linalg::dot(physical_edges, reference.inverse_edges);
    const auto tolerance = affine_tolerance(physical_nodes, dimension);
    const auto is_affine = is_affine_mapping(reference, physical_nodes, jacobian, tolerance);

    CellGeometry cell_geometry;
    cell_geometry.m_mesh_cell_index = cell_index;
    cell_geometry.m_dimension = dimension;
    cell_geometry.m_is_affine = is_affine;
    if (!is_affine) return cell_geometry;
    cell_geometry.m_determinant = xt::linalg::det(jacobian);
    if (is_degenerate(jacobian, cell_geometry.m_determinant)) {
      throw std::invalid_argument("Cell vertices define a degenerate element");
    }
    cell_geometry.m_jacobian = padded_matrix(jacobian, dimension);
    cell_geometry.m_inverse_jacobian = padded_matrix(xt::linalg::inv(jacobian), dimension);
    cell_geometry.m_faces.reserve(reference.faces.size());
    set_affine_faces(cell_geometry, reference, physical_nodes, dimension);
    return cell_geometry;
  }
};

Geometry::Geometry(const mesh::Mesh& mesh) : m_mesh(mesh) {
  const auto& topology = mesh.topology();
  const auto& geometry = mesh.geometry();
  const auto dimension = validated_mesh_dimension(topology, geometry);
  const auto cell_types = topology.cell_types();
  const auto connectivity = topology.conn();

  LOG_DEBUG("Computing DG geometry for a {}D mesh with {} cells", dimension, topology.n_cells());
  const auto cell_nodes = geometry.cell_nodes();
  m_cells.resize(topology.n_cells());
  std::unordered_map<mesh::CellType, ReferenceCellGeometry> reference_geometry;
  for (std::size_t cell_index = 0; cell_index < cell_types.size(); ++cell_index) {
    const auto* cell_type = cell_types[cell_index];
    const auto order = mesh.geometry_order(cell_index);
    const auto& mesh_vertices = connectivity[cell_index];
    if (std::cmp_not_equal(cell_type->dimension(), dimension)) continue;
    auto [entry, inserted] = reference_geometry.try_emplace(cell_type);
    if (inserted) {
      entry->second = make_reference_geometry(cell_type, mesh_vertices.size(), dimension);
    }
    CellGeometry mapping;
    if (order == 1) {
      mapping = Builder::make_cell_geometry(geometry, mesh_vertices, entry->second, dimension,
                                            cell_index);
    } else {
      mapping.m_mesh_cell_index = cell_index;
      mapping.m_dimension = dimension;
      mapping.m_is_affine = false;
    }
    mapping.m_order = order;
    mapping.m_kind = cell_type->kind();
    if (mapping.m_is_affine) {
      const auto anchor = entry->second.basis_vertices[0];
      mapping.m_reference_origin = point_array(entry->second.points[anchor]);
      mapping.m_physical_origin =
          point_array(physical_vertex(geometry, mesh_vertices[anchor], dimension));
    } else {
      const auto store = [&](const auto& nodes) {
        for (auto index : nodes) {
          mapping.m_geometry_nodes.push_back(
              point_array(physical_vertex(geometry, index, dimension)));
        }
      };
      if (order > 1) {
        store(cell_nodes[cell_index]);
      } else {
        store(reference_ordered_vertices(cell_type, mesh_vertices));
      }
      const auto center = mapping.evaluate(mapping.reference_center());
      mapping.m_jacobian = center.jacobian;
      mapping.m_inverse_jacobian = center.inverse_jacobian;
      mapping.m_determinant = center.determinant;
      validate_mapping(mapping);
      Builder::set_curved_faces(mapping, entry->second);
    }
    m_cells[cell_index].emplace(std::move(mapping));
  }
}

namespace {

FacePoint face_reference_point(std::span<const FacePoint> vertices,
                               const std::array<double, 4>& weights, std::size_t dimension) {
  FacePoint point{};
  for (std::size_t k = 0; k < vertices.size(); ++k) {
    for (std::size_t i = 0; i < dimension; ++i) point[i] += weights[k] * vertices[k][i];
  }
  return point;
}

FacePoint reference_face_area(std::span<const FacePoint> vertices, std::array<double, 2> uv,
                              std::size_t dimension) {
  if (dimension == 2) {
    return {0.5 * (vertices[1][1] - vertices[0][1]), 0.5 * (vertices[0][0] - vertices[1][0]), 0};
  }
  if (dimension == 3) return face_area_vector(vertices, uv[0], uv[1]);
  return {1, 0, 0};
}

std::pair<FacePoint, double> map_face_normal(const FacePoint& area, const FacePoint& point,
                                             const FacePoint& center,
                                             const Geometry::CellGeometry::Evaluation& metrics,
                                             std::size_t dimension) {
  double orientation = 0;
  FacePoint normal{};
  // Nanson's formula, oriented in reference space to include reversed cells.
  for (std::size_t j = 0; j < dimension; ++j) {
    orientation += area[j] * (point[j] - center[j]);
    for (std::size_t i = 0; i < dimension; ++i) {
      normal[i] += metrics.inverse_jacobian[3 * j + i] * area[j];
    }
  }
  const auto length = std::hypot(normal[0], normal[1], normal[2]);
  if (!std::isfinite(length) || length == 0 || orientation == 0) {
    throw std::invalid_argument("Invalid DG surface mapping");
  }
  const auto signed_length = std::copysign(length, orientation);
  std::ranges::transform(normal, normal.begin(), [=](double x) { return x / signed_length; });
  return {normal, length};
}

}  // namespace

Geometry::CellGeometry::Evaluation Geometry::CellGeometry::evaluate(
    const std::array<double, 3>& reference) const {
  if (std::ranges::any_of(std::span(reference).first(m_dimension),
                          [](double x) { return !std::isfinite(x); })) {
    throw std::invalid_argument("Reference coordinates must be finite");
  }
  if (!m_is_affine) return evaluate_polynomial(*this, m_geometry_nodes, reference);

  Evaluation output{.point = m_physical_origin,
                    .jacobian = m_jacobian,
                    .inverse_jacobian = m_inverse_jacobian,
                    .determinant = m_determinant};
  for (std::size_t physical_axis = 0; physical_axis < m_dimension; ++physical_axis) {
    for (std::size_t reference_axis = 0; reference_axis < m_dimension; ++reference_axis) {
      output.point[physical_axis] +=
          m_jacobian[physical_axis * 3 + reference_axis] *
          (reference[reference_axis] - m_reference_origin[reference_axis]);
    }
  }
  return output;
}

Geometry::CellGeometry::FaceSample Geometry::CellGeometry::face_sample(
    std::span<const FacePoint> vertices, std::array<double, 2> uv) const {
  if (vertices.size() < m_dimension || vertices.size() > (m_dimension == 3 ? 4 : m_dimension)) {
    throw std::invalid_argument("Invalid reference face");
  }
  const auto weights = detail::face_weights(vertices.size(), uv);
  const auto point = face_reference_point(vertices, weights, m_dimension);
  const auto metrics = evaluate(point);
  const auto area = reference_face_area(vertices, uv, m_dimension);
  const auto [normal, length] =
      map_face_normal(area, point, reference_center(), metrics, m_dimension);
  return {
      .point = metrics.point, .normal = normal, .measure = std::abs(metrics.determinant) * length};
}

bool Geometry::has_cell(std::size_t mesh_cell_index) const {
  return mesh_cell_index < m_cells.size() && m_cells[mesh_cell_index].has_value();
}

const Geometry::CellGeometry& Geometry::cell(std::size_t mesh_cell_index) const {
  if (!has_cell(mesh_cell_index)) {
    throw std::out_of_range("No DG geometry is available for this mesh cell");
  }
  return *m_cells[mesh_cell_index];
}

}  // namespace oiseau::dg
