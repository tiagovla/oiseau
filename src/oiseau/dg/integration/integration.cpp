// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/integration.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/generators/xbuilder.hpp>
#include <xtensor/misc/xmanipulation.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/geometry/cell_mapping.hpp"
#include "oiseau/dg/geometry/face_mapping.hpp"
#include "oiseau/dg/integration/mapped_volume.hpp"
#include "oiseau/dg/integration/quadrature.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
#include "oiseau/dg/quadrature_rule.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/utils/logging.hpp"

namespace oiseau::dg {
namespace detail {

using Matrix = Integration::Matrix;
using Point = std::array<double, 3>;

constexpr FacePermutation IDENTITY_PERMUTATION{0, 1, 2, 3};
constexpr std::array CANONICAL_FACE_KINDS{mesh::CellKind::Point, mesh::CellKind::Interval,
                                          mesh::CellKind::Triangle, mesh::CellKind::Quadrilateral};
constexpr std::array CANONICAL_FACE_MEASURES{1.0, 2.0, 2.0, 4.0};

/// Reference data shared by cells of the same type and order.
struct ReferenceOperators {
  std::shared_ptr<nodal::RefElement> element;  ///< Interpolation basis on the reference cell.
  std::shared_ptr<const Integration::ReferenceRule> volume;  ///< Reference volume quadrature.
  Matrix inverse_vandermonde;           ///< Map nodal values to modal coefficients.
  std::vector<Point> vertices;          ///< Reference vertex coordinates.
  std::vector<std::vector<int>> faces;  ///< Local vertex indices for each face.
};

ReferenceOperators make_reference_operators(mesh::CellKind kind, unsigned order) {
  auto element = nodal::get_ref_element(ref_type_for(kind), order);
  auto inverse_vandermonde = element->inv_v();

  auto volume = std::make_shared<Integration::ReferenceRule>();
  volume->mass = element->mass();
  volume->inverse_mass = element->inv_mass();
  const auto& derivatives = element->d();
  const auto add_operators = [&](const auto& values, Matrix& derivative, Matrix& stiffness,
                                 Matrix& weak_derivative) {
    derivative = values;
    stiffness = xt::linalg::dot(xt::transpose(derivative), volume->mass);
    weak_derivative = xt::linalg::dot(volume->inverse_mass, stiffness);
  };
  if (derivatives.dimension() == 2) {
    add_operators(derivatives, volume->derivative_r, volume->stiffness_r,
                  volume->weak_derivative_r);
  } else {
    add_operators(xt::view(derivatives, xt::all(), xt::all(), 0), volume->derivative_r,
                  volume->stiffness_r, volume->weak_derivative_r);
    add_operators(xt::view(derivatives, xt::all(), xt::all(), 1), volume->derivative_s,
                  volume->stiffness_s, volume->weak_derivative_s);
    if (derivatives.shape()[2] == 3) {
      add_operators(xt::view(derivatives, xt::all(), xt::all(), 2), volume->derivative_t,
                    volume->stiffness_t, volume->weak_derivative_t);
    }
  }
  return {.element = std::move(element),
          .volume = std::move(volume),
          .inverse_vandermonde = std::move(inverse_vandermonde),
          .vertices = {},
          .faces = {}};
}

FacePermutation face_permutation(std::span<const std::size_t> neighbor_positions,
                                 std::size_t corners) {
  if (neighbor_positions.size() != corners) {
    throw std::logic_error("Integration face permutation has the wrong size");
  }

  FacePermutation permutation = IDENTITY_PERMUTATION;
  std::array<bool, 4> seen{};
  for (std::size_t i = 0; i < corners; ++i) {
    const auto position = neighbor_positions[i];
    if (position >= corners || seen[position]) {
      throw std::logic_error("Integration face permutation is invalid");
    }
    permutation[i] = position;
    seen[position] = true;
  }
  return permutation;
}

Matrix interpolation_on_points(const ReferenceOperators& operators, const Matrix& points) {
  const auto vandermonde = operators.element->vandermonde(points);
  return xt::linalg::dot(vandermonde, operators.inverse_vandermonde);
}

Matrix physical_stiffness(const Integration::CellRule& cell, std::size_t physical_axis) {
  if (!cell.reference) return {};
  if (cell.mapped) return cell.mapped->stiffness[physical_axis];
  const auto& reference = *cell.reference;
  const auto has_s = reference.stiffness_s.dimension() == 2;
  const auto has_t = reference.stiffness_t.dimension() == 2;
  if ((physical_axis == 1 && !has_s) || (physical_axis == 2 && !has_t)) return {};
  const auto& inverse_jacobian = cell.inverse_jacobian;
  Matrix stiffness = inverse_jacobian[physical_axis] * reference.stiffness_r;
  if (has_s) stiffness += inverse_jacobian[3 + physical_axis] * reference.stiffness_s;
  if (has_t) stiffness += inverse_jacobian[6 + physical_axis] * reference.stiffness_t;
  stiffness *= cell.volume_jacobian;
  return stiffness;
}

}  // namespace detail

using namespace detail;

namespace {

std::vector<ReferenceOperators> make_group_operators(const mesh::Topology& topology,
                                                     std::span<const Space::ElementGroup> groups,
                                                     int face_dimension,
                                                     std::span<Integration::CellRule> cells) {
  const auto cell_types = topology.cell_types();
  std::vector<ReferenceOperators> reference_operators;
  reference_operators.reserve(groups.size());
  for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
    const auto& group = groups[group_index];
    auto& reference =
        reference_operators.emplace_back(make_reference_operators(group.kind, group.order));
    const auto first_cell = group.cell_indices.front();
    reference.vertices = reference_corners(cell_types[first_cell]);
    reference.faces = cell_types[first_cell]->get_entity_vertices(face_dimension);
    for (std::size_t row = 0; row < group.cell_indices.size(); ++row) {
      auto& cell_rule = cells[group.cell_indices[row]];
      cell_rule.group_index = group_index;
      cell_rule.group_cell_index = row;
    }
  }
  return reference_operators;
}

void set_weak_derivative(std::vector<double>& derivative, const Integration::CellRule& cell,
                         std::size_t dimension, std::size_t physical_axis) {
  if (cell.mapped) {
    const Matrix weak =
        xt::linalg::dot(cell.mapped->inverse_mass, cell.mapped->stiffness[physical_axis]);
    derivative.assign(weak.begin(), weak.end());
    return;
  }
  const auto nodes = cell.node_count();
  const auto& reference = *cell.reference;
  const auto& inverse_jacobian = cell.inverse_jacobian;
  const auto has_s = dimension >= 2;
  const auto has_t = dimension == 3;
  derivative.resize(nodes * nodes);
  for (std::size_t test = 0; test < nodes; ++test) {
    for (std::size_t trial = 0; trial < nodes; ++trial) {
      auto entry = inverse_jacobian[physical_axis] * reference.weak_derivative_r(test, trial);
      if (has_s) {
        entry += inverse_jacobian[3 + physical_axis] * reference.weak_derivative_s(test, trial);
      }
      if (has_t) {
        entry += inverse_jacobian[6 + physical_axis] * reference.weak_derivative_t(test, trial);
      }
      derivative[test * nodes + trial] = entry;
    }
  }
}

void set_volume_rule(Integration::CellRule& cell, const ReferenceOperators& reference,
                     const Geometry::CellGeometry& geometry) {
  cell.reference = reference.volume;
  if (!geometry.is_affine()) {
    cell.mapped = std::make_shared<const Integration::MappedVolume>(
        make_mapped_volume(geometry, *reference.element, *reference.volume));
  }
  cell.volume_jacobian = std::abs(geometry.determinant());
  cell.inverse_jacobian = geometry.inverse_jacobian();

  const auto dimension = geometry.dimension();
  set_weak_derivative(cell.weak_derivative_x, cell, dimension, 0);
  if (dimension >= 2) set_weak_derivative(cell.weak_derivative_y, cell, dimension, 1);
  if (dimension == 3) set_weak_derivative(cell.weak_derivative_z, cell, dimension, 2);
}

FacePermutation inverse_face_permutation(const FacePermutation& permutation, std::size_t corners) {
  auto inverse = IDENTITY_PERMUTATION;
  for (std::size_t corner = 0; corner < corners; ++corner) {
    inverse[permutation[corner]] = corner;
  }
  return inverse;
}

constexpr double NODE_TOLERANCE = 1e-10;

double dot(const Point& a, const Point& b) {
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

Point difference(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

std::vector<double> project_face_coordinates(const ReferenceOperators& reference,
                                             std::size_t dimension) {
  const auto& face = reference.faces.front();

  // Project the volume nodes of one reference face onto its canonical coordinates.
  // Using volume nodes also covers tetrahedral faces whose nodal layout differs from RefTriangle.
  const auto& origin = reference.vertices[face.front()];
  const auto edge_u = difference(reference.vertices[face[1]], origin);
  const auto edge_v =
      dimension == 3 ? difference(reference.vertices[face.back()], origin) : Point{};
  // Solve for coordinates along the face edges, which may be skewed.
  const double aa = dot(edge_u, edge_u);
  const double ab = dot(edge_u, edge_v);
  const double bb = dimension == 3 ? dot(edge_v, edge_v) : 1.0;
  const double gram_determinant = aa * bb - ab * ab;
  const auto& volume_nodes = reference.element->r();
  std::vector<double> coordinates;
  for (std::size_t node = 0; node < volume_nodes.shape()[0]; ++node) {
    Point offset{};
    for (std::size_t reference_axis = 0; reference_axis < dimension; ++reference_axis) {
      offset[reference_axis] = volume_nodes(node, reference_axis) - origin[reference_axis];
    }
    const double ap = dot(edge_u, offset);
    const double bp = dot(edge_v, offset);
    const double u = (bb * ap - ab * bp) / gram_determinant;
    const double v = (aa * bp - ab * ap) / gram_determinant;
    Point residual{};
    for (std::size_t reference_axis = 0; reference_axis < dimension; ++reference_axis) {
      residual[reference_axis] =
          offset[reference_axis] - u * edge_u[reference_axis] - v * edge_v[reference_axis];
    }
    if (dot(residual, residual) > NODE_TOLERANCE * NODE_TOLERANCE) continue;
    coordinates.push_back(2.0 * u - 1.0);
    if (dimension == 3) coordinates.push_back(2.0 * v - 1.0);
  }
  return coordinates;
}

Matrix canonical_face_nodes(const ReferenceOperators& reference, std::size_t dimension) {
  if (dimension == 1) return Matrix::from_shape({1, 0});

  const auto coordinates = project_face_coordinates(reference, dimension);
  const auto count = coordinates.size() / (dimension - 1);
  if (count != reference.element->number_of_face_nodes()) return {};
  Matrix nodes =
      dimension == 2 ? Matrix::from_shape({count}) : Matrix::from_shape({count, std::size_t{2}});
  std::ranges::copy(coordinates, nodes.begin());
  return nodes;
}

std::vector<std::size_t> matching_volume_nodes(const Matrix& points, const Matrix& volume_nodes,
                                               std::size_t dimension) {
  std::vector<std::size_t> nodes;
  nodes.reserve(points.shape()[0]);
  for (std::size_t q = 0; q < points.shape()[0]; ++q) {
    std::size_t node = 0;
    for (; node < volume_nodes.shape()[0]; ++node) {
      const auto* target = points.data() + q * dimension;
      const auto* candidate = volume_nodes.data() + node * dimension;
      if (std::equal(target, target + dimension, candidate,
                     [](double a, double b) { return std::abs(a - b) <= NODE_TOLERANCE; })) {
        break;
      }
    }
    if (node == volume_nodes.shape()[0] || std::ranges::find(nodes, node) != nodes.end()) return {};
    nodes.push_back(node);
  }
  return nodes;
}

// Map a canonical line, triangle or square into the parent reference cell.
std::vector<Point> patch_vertices(const ReferenceOperators& reference, std::size_t face,
                                  std::span<const std::array<double, 2>> coordinates,
                                  std::size_t dimension) {
  Matrix nodes = dimension == 2 ? Matrix::from_shape({coordinates.size()})
                                : Matrix::from_shape({coordinates.size(), dimension - 1});
  for (std::size_t i = 0; i < coordinates.size(); ++i) {
    std::copy_n(coordinates[i].begin(), dimension - 1, nodes.data() + i * (dimension - 1));
  }
  const auto points = face_points(reference.vertices, reference.faces[face], dimension,
                                  IDENTITY_PERMUTATION, nodes);
  std::vector<Point> vertices(coordinates.size());
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    std::copy_n(points.data() + i * dimension, dimension, vertices[i].begin());
  }
  return vertices;
}

std::vector<Point> ordered_corners(const ReferenceOperators& reference, std::size_t face,
                                   const FacePermutation& permutation) {
  const auto& indices = reference.faces[face];
  std::vector<Point> points(indices.size());
  for (std::size_t i = 0; i < indices.size(); ++i) {
    points[i] = reference.vertices[indices[permutation[i]]];
  }
  return points;
}

}  // namespace

namespace detail {

/// Construct integration rules for whole faces and mortars.
class FaceRuleBuilder {
  using ReferenceFaceRule = Integration::ReferenceFaceRule;
  using NodalFaceRule = Integration::NodalFaceRule;
  using FaceKey = std::tuple<std::size_t, std::size_t, unsigned, FacePermutation>;
  using NodalKey = std::tuple<std::size_t, std::size_t, FacePermutation>;

 public:
  /// Bind the element groups and geometric data.
  FaceRuleBuilder(std::span<const Space::ElementGroup> groups,
                  std::span<const ReferenceOperators> references, const Geometry& geometry)
      : m_groups(groups),
        m_references(references),
        m_dimension(geometry.mesh().topology().dimension()),
        m_geometry(geometry) {}

  /// Attach integration rules to the faces of one cell.
  void add_cell_faces(std::vector<Integration::CellRule>& cells, std::size_t cell_index,
                      std::span<const Connectivity::FaceConnection> face_connections,
                      const Geometry::CellGeometry& geometry) {
    auto& cell_rule = cells[cell_index];
    const auto group_index = cell_rule.group_index;
    const auto& local_faces = m_references[group_index].faces;
    cell_rule.m_face_rules.reserve(local_faces.size());
    for (std::size_t face_index = 0; face_index < local_faces.size(); ++face_index) {
      const auto& connection = face_connections[face_index];
      if (!connection.mortars.empty()) {
        for (const auto& mortar : connection.mortars) {
          add_mortar(cell_rule, cells.at(mortar.neighbor_cell), face_index, mortar, geometry);
        }
        continue;
      }
      auto& face_rule = cell_rule.m_face_rules.emplace_back();
      face_rule.local_face = face_index;
      const auto corners = local_faces[face_index].size();
      auto neighbor_group = group_index;
      auto quadrature_order = m_groups[group_index].order;
      auto interior_permutation = IDENTITY_PERMUTATION;
      auto exterior_permutation = IDENTITY_PERMUTATION;
      if (connection.exact) {
        const auto& exact = *connection.exact;
        face_rule.neighbor_cell = exact.neighbor_cell;
        const auto& neighbor = cells.at(exact.neighbor_cell);
        if (!neighbor.has_group()) {
          throw std::invalid_argument("Integration neighbor cell is absent from Space");
        }
        neighbor_group = neighbor.group_index;
        quadrature_order = std::max(quadrature_order, m_groups[neighbor_group].order);
        const auto permutation = face_permutation(exact.vertex_permutation, corners);
        // Use the lower-indexed cell's face ordering in 3D so both cells sample the same
        // points in the same order, even for nonsymmetric cubature.
        if (geometry.dimension() == 3 && exact.neighbor_cell < cell_index) {
          interior_permutation = inverse_face_permutation(permutation, corners);
        } else {
          exterior_permutation = permutation;
        }
      }
      const auto* remote =
          connection.exact ? &m_geometry.cell(connection.exact->neighbor_cell) : nullptr;
      const auto geometry_order =
          remote ? std::max(geometry.order(), remote->order()) : geometry.order();
      quadrature_order += geometry_order - 1;
      face_rule.interior =
          face_reference(group_index, face_index, quadrature_order, interior_permutation);
      if (connection.exact) {
        face_rule.exterior = face_reference(neighbor_group, connection.exact->neighbor_face,
                                            quadrature_order, exterior_permutation);
      }
      if (cell_rule.mapped) {
        const auto vertices =
            ordered_corners(m_references[group_index], face_index, interior_permutation);
        std::vector<Point> other;
        if (remote && geometry_order > 1) {
          other = ordered_corners(m_references[neighbor_group], connection.exact->neighbor_face,
                                  exterior_permutation);
        }
        set_surface_rule(face_rule, cell_rule, geometry, vertices, remote, other);
        continue;
      }

      const auto& face_geometry = geometry.faces()[face_index];
      face_rule.m_outward_normal = face_geometry.outward_normal;
      face_rule.m_weight_scale = face_geometry.measure / CANONICAL_FACE_MEASURES[corners - 1];
      face_rule.m_lift_scale = face_rule.m_weight_scale / cell_rule.volume_jacobian;
      if (remote && !remote->is_affine()) continue;
      // Space groups are keyed by cell type and polynomial order.
      if (group_index != neighbor_group) continue;
      const auto neighbor_face =
          connection.exact ? connection.exact->neighbor_face : Connectivity::NO_NEIGHBOR;
      set_nodal_face_rules(face_rule, group_index, face_index, neighbor_face, interior_permutation,
                           exterior_permutation);
    }
  }

 private:
  static void set_surface_rule(Integration::FaceRule& face, const Integration::CellRule& cell,
                               const Geometry::CellGeometry& geometry,
                               std::span<const Point> vertices,
                               const Geometry::CellGeometry* neighbor,
                               std::span<const Point> other) {
    const auto& quadrature = *face.interior->quadrature;
    auto surface = std::make_shared<Integration::FaceRule::SurfaceRule>();
    surface->normals.reserve(face.point_count());
    surface->weights.reserve(face.point_count());
    surface->lift = xt::linalg::dot(face.interior->trace, xt::transpose(cell.inverse_mass()));
    for (std::size_t q = 0; q < face.point_count(); ++q) {
      const auto uv = face_coordinates(vertices.size(), quadrature.nodes, q);
      const auto sample = geometry.face_sample(vertices, uv);
      if (neighbor && (geometry.order() > 1 || neighbor->order() > 1)) {
        const auto remote = neighbor->face_sample(other, uv);
        const auto scale = std::max(sample.measure, remote.measure);
        if (std::abs(sample.measure - remote.measure) > NODE_TOLERANCE * scale) {
          throw std::invalid_argument("Curved interface surface Jacobians disagree");
        }
        for (std::size_t d = 0; d < geometry.dimension(); ++d) {
          const auto tolerance = NODE_TOLERANCE * std::max(1.0, std::abs(sample.point[d]));
          if (std::abs(sample.point[d] - remote.point[d]) > tolerance ||
              std::abs(sample.normal[d] + remote.normal[d]) > NODE_TOLERANCE) {
            throw std::invalid_argument("Incompatible curved interface geometry");
          }
        }
      }
      const auto weight = quadrature.weights(q) * sample.measure;
      surface->normals.push_back(sample.normal);
      surface->weights.push_back(weight);
      for (std::size_t i = 0; i < cell.node_count(); ++i) surface->lift(q, i) *= weight;
    }
    face.m_surface = std::move(surface);
  }

  void add_mortar(Integration::CellRule& cell, const Integration::CellRule& neighbor,
                  std::size_t face_index, const Connectivity::FaceConnection::Mortar& mortar,
                  const Geometry::CellGeometry& geometry) {
    if (!neighbor.has_group()) throw std::invalid_argument("Mortar neighbor is absent from Space");
    const auto& local = m_references[cell.group_index];
    const auto& remote = m_references[neighbor.group_index];
    const auto vertices = patch_vertices(local, face_index, mortar.interior, m_dimension);
    const auto other = patch_vertices(remote, mortar.neighbor_face, mortar.exterior, m_dimension);
    // Restricting Q_p to an oblique patch can double its degree along a mortar axis.
    const auto trace_order = [&](std::size_t group, std::size_t face, const auto& patch) {
      const auto order = m_groups[group].order;
      if (m_references[group].faces[face].size() != 4) return order;
      for (std::size_t i = 0; i < patch.size(); ++i) {
        const auto& a = patch[i];
        const auto& b = patch[(i + 1) % patch.size()];
        if (std::abs(a[0] - b[0]) > NODE_TOLERANCE && std::abs(a[1] - b[1]) > NODE_TOLERANCE) {
          return 2U * order;
        }
      }
      return order;
    };
    const auto& neighbor_geometry = m_geometry.cell(mortar.neighbor_cell);
    const auto order =
        std::max(geometry.order(), neighbor_geometry.order()) - 1 +
        std::max(trace_order(cell.group_index, face_index, mortar.interior),
                 trace_order(neighbor.group_index, mortar.neighbor_face, mortar.exterior));
    const auto kind = CANONICAL_FACE_KINDS.at(vertices.size() - 1);
    const auto quadrature =
        std::make_shared<const QuadratureRule>(make_face_quadrature(kind, order));
    const auto build = [&](const ReferenceOperators& reference, const std::vector<Point>& corners) {
      constexpr std::array indices{0, 1, 2, 3};
      auto points = face_points(corners, std::span(indices).first(corners.size()), m_dimension,
                                IDENTITY_PERMUTATION, quadrature->nodes);
      return build_reference(reference, quadrature, std::move(points));
    };
    auto& face = cell.m_face_rules.emplace_back();
    face.local_face = face_index;
    face.neighbor_cell = mortar.neighbor_cell;
    face.interior = build(local, vertices);
    face.exterior = build(remote, other);
    set_surface_rule(face, cell, geometry, vertices, &neighbor_geometry, other);
  }

  void set_nodal_face_rules(Integration::FaceRule& face_rule, std::size_t group_index,
                            std::size_t face_index, std::size_t neighbor_face,
                            const FacePermutation& interior_permutation,
                            const FacePermutation& exterior_permutation) {
    const auto interior = nodal_face_reference(group_index, face_index, interior_permutation);
    if (face_rule.is_boundary()) {
      face_rule.interior_nodal = interior;
      return;
    }
    if (!interior) return;

    const auto exterior = nodal_face_reference(group_index, neighbor_face, exterior_permutation);
    if (!exterior) return;
    face_rule.interior_nodal = interior;
    face_rule.exterior_nodal = exterior;
  }

  std::shared_ptr<const ReferenceFaceRule> face_reference(std::size_t group_index,
                                                          std::size_t face_index, unsigned order,
                                                          const FacePermutation& permutation) {
    const auto& reference = m_references[group_index];
    const auto& vertices = reference.faces.at(face_index);
    const auto face_kind = CANONICAL_FACE_KINDS.at(vertices.size() - 1);
    const auto face_order = face_kind == mesh::CellKind::Point ? 0U : order;
    const FaceKey key{group_index, face_index, face_order, permutation};
    if (const auto found = m_face_rules.find(key); found != m_face_rules.end()) {
      return found->second;
    }

    auto& quadrature = m_quadratures[{face_kind, face_order}];
    if (!quadrature) {
      quadrature =
          std::make_shared<const QuadratureRule>(make_face_quadrature(face_kind, face_order));
    }
    auto points =
        face_points(reference.vertices, vertices, m_dimension, permutation, quadrature->nodes);
    auto rule = build_reference(reference, quadrature, std::move(points));
    m_face_rules.emplace(key, rule);
    return rule;
  }

  static std::shared_ptr<const ReferenceFaceRule> build_reference(
      const ReferenceOperators& reference, const std::shared_ptr<const QuadratureRule>& quadrature,
      Matrix points) {
    Matrix trace = interpolation_on_points(reference, points);
    Matrix lift = xt::linalg::dot(trace, xt::transpose(reference.volume->inverse_mass));
    for (std::size_t q = 0; q < quadrature->weights.size(); ++q) {
      for (std::size_t node = 0; node < lift.shape()[1]; ++node) {
        lift(q, node) *= quadrature->weights(q);
      }
    }
    return std::make_shared<const ReferenceFaceRule>(
        ReferenceFaceRule{.quadrature = quadrature,
                          .trace = std::move(trace),
                          .lift = std::move(lift),
                          .points = std::move(points)});
  }

  std::shared_ptr<const NodalFaceRule> nodal_face_reference(std::size_t group_index,
                                                            std::size_t face_index,
                                                            const FacePermutation& permutation) {
    const NodalKey key{group_index, face_index, permutation};
    auto [entry, inserted] = m_nodal_faces.try_emplace(key);
    if (!inserted) return entry->second;

    const auto& reference = m_references[group_index];
    auto [canonical, new_group] = m_canonical_nodes.try_emplace(group_index);
    if (new_group) canonical->second = canonical_face_nodes(reference, m_dimension);
    if (canonical->second.dimension() == 0) return {};
    const auto points = face_points(reference.vertices, reference.faces[face_index], m_dimension,
                                    permutation, canonical->second);
    auto nodes = matching_volume_nodes(points, reference.element->r(), m_dimension);
    if (nodes.empty()) return {};

    const auto reference_face_rule =
        face_reference(group_index, face_index, m_groups[group_index].order, IDENTITY_PERMUTATION);
    Matrix face_node_trace =
        Matrix::from_shape({reference_face_rule->trace.shape()[0], nodes.size()});
    for (std::size_t q = 0; q < face_node_trace.shape()[0]; ++q) {
      for (std::size_t node = 0; node < nodes.size(); ++node) {
        face_node_trace(q, node) = reference_face_rule->trace(q, nodes[node]);
      }
    }
    // Integrate the interpolated nodal flux with the full face mass matrix.
    Matrix lift = xt::linalg::dot(xt::transpose(face_node_trace), reference_face_rule->lift);
    entry->second = std::make_shared<const NodalFaceRule>(
        NodalFaceRule{.nodes = std::move(nodes), .lift = std::move(lift)});
    return entry->second;
  }

  std::span<const Space::ElementGroup> m_groups;
  std::span<const ReferenceOperators> m_references;
  std::size_t m_dimension;
  const Geometry& m_geometry;
  std::map<std::pair<mesh::CellKind, unsigned>, std::shared_ptr<const QuadratureRule>>
      m_quadratures;
  std::map<FaceKey, std::shared_ptr<const ReferenceFaceRule>> m_face_rules;
  std::map<std::size_t, Matrix> m_canonical_nodes;
  std::map<NodalKey, std::shared_ptr<const NodalFaceRule>> m_nodal_faces;
};

}  // namespace detail

Integration::Integration(const mesh::Mesh& mesh, const Space& space,
                         const Connectivity& connectivity, const Geometry& geometry) {
  if (&space.mesh() != &mesh || &connectivity.mesh() != &mesh || &geometry.mesh() != &mesh) {
    throw std::invalid_argument("Integration inputs must refer to the same mesh");
  }

  const auto groups = space.element_groups();
  const auto& topology = mesh.topology();
  const auto cell_count = topology.n_cells();
  const auto dimension = topology.dimension();
  LOG_DEBUG("Precomputing DG volume and face integration rules for {} groups", groups.size());
  m_cells.resize(cell_count);
  const auto reference_operators = make_group_operators(topology, groups, dimension - 1, m_cells);

  detail::FaceRuleBuilder face_rules(groups, reference_operators, geometry);
  for (std::size_t cell_index = 0; cell_index < cell_count; ++cell_index) {
    auto& cell_rule = m_cells[cell_index];
    if (!cell_rule.has_group()) continue;

    const auto& cell_geometry = geometry.cell(cell_index);
    set_volume_rule(cell_rule, reference_operators[cell_rule.group_index], cell_geometry);
  }
  for (std::size_t cell_index = 0; cell_index < cell_count; ++cell_index) {
    if (!m_cells[cell_index].has_group()) continue;
    face_rules.add_cell_faces(m_cells, cell_index, connectivity.faces(cell_index),
                              geometry.cell(cell_index));
  }
}

Integration::Integration(const Space& space, FaceMatching face_matching)
    : Integration(space.mesh(), space, Connectivity(space.geometry(), face_matching),
                  space.geometry()) {}

Integration::Matrix Integration::CellRule::mass() const {
  if (!reference) return {};
  if (mapped) return mapped->mass;
  return volume_jacobian * reference->mass;
}

Integration::Matrix Integration::CellRule::inverse_mass() const {
  if (!reference) return {};
  if (mapped) return mapped->inverse_mass;
  return reference->inverse_mass / volume_jacobian;
}

Integration::Matrix Integration::CellRule::stiffness_x() const {
  return physical_stiffness(*this, 0);
}

Integration::Matrix Integration::CellRule::stiffness_y() const {
  return physical_stiffness(*this, 1);
}

Integration::Matrix Integration::CellRule::stiffness_z() const {
  return physical_stiffness(*this, 2);
}

const Integration::CellRule& Integration::cell(std::size_t mesh_cell_index) const {
  return m_cells.at(mesh_cell_index);
}

}  // namespace oiseau::dg
