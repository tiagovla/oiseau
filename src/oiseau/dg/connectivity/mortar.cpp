// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/geometry/cell_mapping.hpp"
#include "oiseau/dg/geometry/face_mapping.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau::dg {
namespace {

using Point = std::array<double, 3>;
using Point2 = std::array<double, 2>;
using Connection = Connectivity::FaceConnection;

constexpr double geometric_epsilon = 1e-10;

Point add(Point a, const Point& b) {
  for (std::size_t i = 0; i < 3; ++i) a[i] += b[i];
  return a;
}
Point subtract(Point a, const Point& b) {
  for (std::size_t i = 0; i < 3; ++i) a[i] -= b[i];
  return a;
}
Point scale(Point a, double factor) {
  std::ranges::transform(a, a.begin(), [=](double value) { return value * factor; });
  return a;
}
double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Point cross(const Point& a, const Point& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double length(const Point& a) { return std::sqrt(dot(a, a)); }
double distance(const Point& a, const Point& b) { return length(subtract(a, b)); }
double cross2(Point2 a, Point2 b) { return a[0] * b[1] - a[1] * b[0]; }
Point2 subtract2(Point2 a, Point2 b) { return {a[0] - b[0], a[1] - b[1]}; }
Point2 add2(Point2 a, Point2 b) { return {a[0] + b[0], a[1] + b[1]}; }
Point2 scale2(Point2 a, double factor) { return {a[0] * factor, a[1] * factor}; }
double distance2(Point2 a, Point2 b) {
  const auto d = subtract2(a, b);
  return std::sqrt(d[0] * d[0] + d[1] * d[1]);
}

Point point_at(const mesh::Geometry& geometry, std::size_t vertex) {
  const auto dim = geometry.dim();
  const auto coordinates = geometry.x();
  if (dim < 1 || dim > 3 || vertex >= coordinates.size() / dim) {
    throw std::invalid_argument("Mesh geometry does not contain coordinates for every vertex");
  }
  Point point{};
  for (std::size_t axis = 0; axis < dim; ++axis) point[axis] = coordinates[vertex * dim + axis];
  if (std::ranges::any_of(point, [](double value) { return !std::isfinite(value); })) {
    throw std::invalid_argument("Face coordinates must be finite");
  }
  return point;
}

Point cell_center(const mesh::Geometry& geometry, const std::vector<std::size_t>& vertices) {
  Point center{};
  if (vertices.empty()) return center;
  for (const auto vertex : vertices) center = add(center, point_at(geometry, vertex));
  return scale(center, 1.0 / static_cast<double>(vertices.size()));
}

struct Face {
  std::size_t cell{}, face{};
  Connection* connection{};
  Point center{};
  std::vector<Point> vertices;
  std::vector<Point> reference_vertices;
  const Geometry::CellGeometry* mapping{};
  bool curved() const { return mapping->order() > 1; }
  Point low{}, high{};
  double tolerance = 0.0;
  bool triangle() const { return vertices.size() == 3; }
};

void connect(const Face& a, const Face& b, const std::vector<Point2>& left,
             const std::vector<Point2>& right) {
  a.connection->mortars.push_back(
      {.neighbor_cell = b.cell, .neighbor_face = b.face, .interior = left, .exterior = right});
  b.connection->mortars.push_back(
      {.neighbor_cell = a.cell, .neighbor_face = a.face, .interior = right, .exterior = left});
}

Point eval(const Face& face, Point2 uv);
std::pair<Point, Point> tangents(const Face& face, Point2 uv);

bool inverse_edge(const Face& face, const Point& point, double tolerance, double& u) {
  const auto chord = subtract(face.vertices[1], face.vertices[0]);
  const auto chord2 = dot(chord, chord);
  if (chord2 <= tolerance * tolerance) return false;
  u = std::clamp(2.0 * dot(subtract(point, face.vertices[0]), chord) / chord2 - 1.0, -1.0, 1.0);
  for (int iteration = 0; iteration < 40; ++iteration) {
    const auto residual = subtract(eval(face, {u, 0.0}), point);
    const auto tangent = tangents(face, {u, 0.0}).first;
    const auto tangent2 = dot(tangent, tangent);
    if (tangent2 <= tolerance * tolerance) return false;
    const auto previous = u;
    const auto delta = dot(tangent, residual) / tangent2;
    u = std::clamp(u - delta, -1.0, 1.0);
    if (!std::isfinite(u)) return false;
    if (std::abs(u - previous) <= 1e-12) break;
  }
  return distance(eval(face, {u, 0.0}), point) <= tolerance;
}

void match_edges(const Face& a, const Face& b, double tolerance) {
  const auto da = subtract(a.vertices[1], a.vertices[0]);
  const auto db = subtract(b.vertices[1], b.vertices[0]);
  const auto length_a = length(da);
  const auto length_b = length(db);
  if (std::min(length_a, length_b) <= tolerance) throw std::invalid_argument("Degenerate DG edge");
  const auto offset0 = subtract(b.vertices[0], a.vertices[0]);
  const auto offset1 = subtract(b.vertices[1], a.vertices[0]);
  if (length(cross(da, offset0)) > tolerance * length_a ||
      length(cross(da, offset1)) > tolerance * length_a) {
    return;
  }

  // Project both endpoints onto the first edge, then intersect with its unit interval.
  const auto b0 = dot(offset0, da) / dot(da, da);
  const auto b1 = dot(offset1, da) / dot(da, da);
  const auto lower = std::max(0.0, std::min(b0, b1));
  const auto upper = std::min(1.0, std::max(b0, b1));
  if ((upper - lower) * length_a <= tolerance) return;
  const auto side_a = cross(da, subtract(a.center, a.vertices[0]));
  const auto side_b = cross(da, subtract(b.center, a.vertices[0]));
  if (dot(side_a, side_b) >= 0.0) {
    throw std::invalid_argument("Geometrically matched edges have cells on the same side");
  }
  const auto on_b = [&](double t) { return 2.0 * (t - b0) / (b1 - b0) - 1.0; };
  connect(a, b, {{2 * lower - 1, 0}, {2 * upper - 1, 0}}, {{on_b(lower), 0}, {on_b(upper), 0}});
}

void validate_edge(const Face& face) {
  std::vector<Point2> intervals;
  for (const auto& mortar : face.connection->mortars) {
    const auto a = mortar.interior[0][0], b = mortar.interior[1][0];
    intervals.push_back({std::min(a, b), std::max(a, b)});
  }
  std::ranges::sort(intervals);
  double start = -1.0;
  for (const auto& interval : intervals) {
    if (std::abs(interval[0] - start) > geometric_epsilon) {
      throw std::invalid_argument("Nonconforming edge has a gap or overlap");
    }
    start = interval[1];
  }
  if (std::abs(start - 1.0) > geometric_epsilon) {
    throw std::invalid_argument("Incomplete edge coverage");
  }
}

std::vector<Point2> canonical_polygon(bool triangle) {
  if (triangle) return {{-1.0, -1.0}, {1.0, -1.0}, {-1.0, 1.0}};
  return {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
}

Point eval(const Face& face, Point2 uv) {
  if (face.curved()) return face.mapping->face_sample(face.reference_vertices, uv).point;
  const auto weights = detail::face_weights(face.vertices.size(), uv);
  Point result{};
  for (std::size_t i = 0; i < face.vertices.size(); ++i) {
    result = add(result, scale(face.vertices[i], weights[i]));
  }
  return result;
}

std::pair<Point, Point> tangents(const Face& face, Point2 uv) {
  if (!face.curved()) return detail::face_tangents(face.vertices, uv[0], uv[1]);
  const auto [reference_u, reference_v] =
      detail::face_tangents(face.reference_vertices, uv[0], uv[1]);
  const auto weights = detail::face_weights(face.reference_vertices.size(), uv);
  Point reference{};
  for (std::size_t corner = 0; corner < face.reference_vertices.size(); ++corner) {
    reference = add(reference, scale(face.reference_vertices[corner], weights[corner]));
  }
  const auto metrics = face.mapping->evaluate(reference);
  Point physical_u{}, physical_v{};
  for (std::size_t physical_axis = 0; physical_axis < face.mapping->dimension(); ++physical_axis) {
    for (std::size_t reference_axis = 0; reference_axis < face.mapping->dimension();
         ++reference_axis) {
      physical_u[physical_axis] +=
          metrics.jacobian[physical_axis * 3 + reference_axis] * reference_u[reference_axis];
      physical_v[physical_axis] +=
          metrics.jacobian[physical_axis * 3 + reference_axis] * reference_v[reference_axis];
    }
  }
  return {physical_u, physical_v};
}

// Solve the two tangential least-squares equations. A planar triangle needs one step.
bool inverse(const Face& face, const Point& point, double tolerance, Point2& uv,
             bool bounded = false) {
  if (face.vertices.size() == 2) return inverse_edge(face, point, tolerance, uv[0]);
  uv = face.triangle() ? Point2{-1.0 / 3.0, -1.0 / 3.0} : Point2{0.0, 0.0};
  for (int iteration = 0; iteration < 50; ++iteration) {
    const auto residual = subtract(eval(face, uv), point);
    const auto [du, dv] = tangents(face, uv);
    const auto a = dot(du, du);
    const auto b = dot(du, dv);
    const auto c = dot(dv, dv);
    const auto determinant = a * c - b * b;
    if (determinant <= tolerance * tolerance * tolerance * tolerance) return false;
    const auto r0 = dot(du, residual);
    const auto r1 = dot(dv, residual);
    const auto delta_u = (c * r0 - b * r1) / determinant;
    const auto delta_v = (a * r1 - b * r0) / determinant;
    const auto previous = uv;
    uv[0] -= delta_u;
    uv[1] -= delta_v;
    if (!std::isfinite(uv[0]) || !std::isfinite(uv[1])) return false;
    if (bounded) {
      std::ranges::transform(uv, uv.begin(), [](double x) { return std::clamp(x, -1.0, 1.0); });
      if (face.triangle() && uv[0] + uv[1] > 0) {
        const auto correction = (uv[0] + uv[1]) / 2;
        uv[0] -= correction;
        uv[1] -= correction;
      }
    }
    if ((face.triangle() && !face.curved()) || distance2(uv, previous) <= 1e-12) {
      break;
    }
  }
  return distance(eval(face, uv), point) <= tolerance;
}

double signed_area(const std::vector<Point2>& polygon) {
  double sum = 0.0;
  for (std::size_t i = 0; i < polygon.size(); ++i) {
    sum += cross2(polygon[i], polygon[(i + 1) % polygon.size()]);
  }
  return sum / 2.0;
}

void remove_duplicate_vertices(std::vector<Point2>& polygon, double tolerance) {
  std::size_t count = 0;
  for (const auto point : polygon) {
    if (count == 0 || distance2(polygon[count - 1], point) > tolerance) polygon[count++] = point;
  }
  polygon.resize(count);
  if (count > 1 && distance2(polygon.front(), polygon.back()) <= tolerance) polygon.pop_back();
}

std::vector<Point2> intersect_polygons(std::vector<Point2> subject, const std::vector<Point2>& clip,
                                       double tolerance) {
  const auto orientation = signed_area(clip) >= 0.0 ? 1.0 : -1.0;
  for (std::size_t edge = 0; edge < clip.size() && !subject.empty(); ++edge) {
    const auto a = clip[edge];
    const auto b = clip[(edge + 1) % clip.size()];
    const auto direction = subtract2(b, a);
    std::vector<Point2> output;
    for (std::size_t i = 0; i < subject.size(); ++i) {
      const auto start = subject[i];
      const auto end = subject[(i + 1) % subject.size()];
      const auto start_side = orientation * cross2(direction, subtract2(start, a));
      const auto end_side = orientation * cross2(direction, subtract2(end, a));
      const auto start_inside = start_side >= -tolerance;
      const auto end_inside = end_side >= -tolerance;
      if (start_inside != end_inside) {
        const auto segment = subtract2(end, start);
        const auto denominator = cross2(direction, segment);
        if (std::abs(denominator) > tolerance) {
          const auto t = cross2(direction, subtract2(a, start)) / denominator;
          output.push_back(add2(start, scale2(segment, t)));
        }
      }
      if (end_inside) output.push_back(end);
    }
    remove_duplicate_vertices(output, tolerance);
    subject = std::move(output);
  }
  return subject;
}

bool boxes_overlap(const Face& a, const Face& b, double tolerance) {
  for (std::size_t axis = 0; axis < 3; ++axis) {
    if (a.high[axis] + tolerance < b.low[axis] || b.high[axis] + tolerance < a.low[axis]) {
      return false;
    }
  }
  return true;
}

Point2 centroid(const std::vector<Point2>& polygon) {
  Point2 sum{};
  for (const auto& point : polygon) sum = add2(sum, point);
  return scale2(sum, 1.0 / polygon.size());
}

// Curved refinement inherits a restriction of the parent parameterization.
// Invert only within the parent. Extrapolating a valid cell can cross a fold.
bool match_child(const Face& parent, const Face& child, double tolerance) {
  std::vector<Point2> projected;
  for (const auto& point : child.vertices) {
    Point2 uv{};
    if (!inverse(parent, point, tolerance, uv, true)) return false;
    projected.push_back(uv);
  }
  const auto canonical = child.vertices.size() == 2 ? std::vector<Point2>{{-1, 0}, {1, 0}}
                                                    : canonical_polygon(child.triangle());
  const auto check = [&](Point2 a, Point2 b) {
    if (distance(eval(parent, a), eval(child, b)) > tolerance) {
      throw std::invalid_argument("Incompatible curved DG faces");
    }
  };
  for (std::size_t i = 0; i < projected.size(); ++i) {
    const auto j = (i + 1) % projected.size();
    check(scale2(add2(projected[i], projected[j]), 0.5),
          scale2(add2(canonical[i], canonical[j]), 0.5));
  }
  const auto mid = centroid(projected);
  check(mid, centroid(canonical));
  const auto parent_normal = parent.mapping->face_sample(parent.reference_vertices, mid).normal;
  const auto child_normal =
      child.mapping->face_sample(child.reference_vertices, centroid(canonical)).normal;
  if (dot(parent_normal, child_normal) >= 0) {
    throw std::invalid_argument("Matched curved faces have cells on the same side");
  }
  connect(parent, child, projected, canonical);
  return true;
}

// The two maps must agree between corners, including on a bilinear saddle.
void match_surfaces(const Face& a, const Face& b, double tolerance) {
  std::vector<Point2> projected;
  for (const auto point : b.vertices) {
    Point2 uv{};
    if (!inverse(a, point, tolerance, uv)) return;
    projected.push_back(uv);
  }
  const auto overlap =
      intersect_polygons(canonical_polygon(a.triangle()), projected, geometric_epsilon);
  if (overlap.size() < 3 || std::abs(signed_area(overlap)) <= geometric_epsilon) return;
  if (overlap.size() > 4) throw std::invalid_argument("Mortar must be triangular or quadrilateral");

  std::vector<Point2> exterior;
  for (const auto point : overlap) {
    Point2 uv{};
    if (!inverse(b, eval(a, point), tolerance, uv)) {
      throw std::invalid_argument("Incompatible DG face mappings");
    }
    exterior.push_back(uv);
  }
  const auto check = [&](Point2 left, Point2 right) {
    if (distance(eval(a, left), eval(b, right)) > tolerance) {
      throw std::invalid_argument("Incompatible DG face mappings");
    }
  };
  for (std::size_t i = 0; i < overlap.size(); ++i) {
    const auto j = (i + 1) % overlap.size();
    check(scale2(add2(overlap[i], overlap[j]), 0.5), scale2(add2(exterior[i], exterior[j]), 0.5));
  }
  const auto center = centroid(overlap);
  check(center, centroid(exterior));
  const auto [du, dv] = tangents(a, center);
  const auto normal = cross(du, dv);
  const auto p = eval(a, center);
  if (dot(normal, subtract(a.center, p)) * dot(normal, subtract(b.center, p)) >= 0.0) {
    throw std::invalid_argument("Geometrically matched faces have cells on the same side");
  }
  connect(a, b, overlap, exterior);
}

void validate_surface(const Face& face) {
  const auto& mortars = face.connection->mortars;
  double area = 0.0;
  for (std::size_t i = 0; i < mortars.size(); ++i) {
    const auto& patch = mortars[i].interior;
    area += std::abs(signed_area(patch));
    for (std::size_t j = 0; j < i; ++j) {
      const auto overlap = intersect_polygons(patch, mortars[j].interior, geometric_epsilon);
      if (std::abs(signed_area(overlap)) > geometric_epsilon) {
        throw std::invalid_argument("Nonconforming face matches overlap ambiguously");
      }
    }
  }
  if (std::abs(area - (face.triangle() ? 2.0 : 4.0)) > 10.0 * geometric_epsilon) {
    throw std::invalid_argument("Incomplete face coverage");
  }
}

}  // namespace

void Connectivity::match_geometric_faces(const Geometry& mappings) {
  const auto& geometry = m_mesh.geometry();
  const auto& topology = m_mesh.topology();
  const auto dimension = topology.dimension();
  if (geometry.dim() < static_cast<unsigned>(dimension) || geometry.dim() > 3 ||
      geometry.x().size() % geometry.dim() != 0) {
    throw std::invalid_argument("Invalid coordinates for geometric face matching");
  }

  std::vector<Face> candidates;
  const auto cells = topology.conn();
  for (std::size_t cell = 0; cell < m_faces.size(); ++cell) {
    if (m_faces[cell].empty()) continue;
    const auto local = topology.cell_types()[cell]->get_entity_vertices(dimension - 1);
    const auto center = cell_center(geometry, cells[cell]);
    const auto& mapping = mappings.cell(cell);
    const auto corners = detail::reference_corners(topology.cell_types()[cell]);
    for (std::size_t f = 0; f < local.size(); ++f) {
      auto& connection = m_faces[cell][f];
      if (!connection.is_boundary()) continue;
      Face face{.cell = cell,
                .face = f,
                .connection = &connection,
                .center = center,
                .vertices = {},
                .reference_vertices = {},
                .mapping = &mapping};
      for (const auto index : local[f]) {
        face.reference_vertices.push_back(corners[index]);
        const auto point = point_at(geometry, cells[cell].at(index));
        if (face.vertices.empty()) face.low = face.high = point;
        face.vertices.push_back(point);
        for (std::size_t axis = 0; axis < 3; ++axis) {
          face.low[axis] = std::min(face.low[axis], point[axis]);
          face.high[axis] = std::max(face.high[axis], point[axis]);
        }
      }
      if (face.curved()) {
        // Corner boxes alone can miss the bulge of a refined curved face.
        for (const auto node : geometry.cell_nodes()[cell]) {
          const auto point = point_at(geometry, node);
          for (std::size_t axis = 0; axis < 3; ++axis) {
            face.low[axis] = std::min(face.low[axis], point[axis]);
            face.high[axis] = std::max(face.high[axis], point[axis]);
          }
        }
      }
      face.tolerance = geometric_epsilon * distance(face.low, face.high);
      if (face.tolerance == 0) throw std::invalid_argument("Degenerate DG face");
      candidates.push_back(std::move(face));
    }
  }

  // Sweep bounding boxes so distant faces never enter the geometric intersection tests.
  std::ranges::stable_sort(candidates, {}, [](const Face& face) { return face.low[0]; });
  for (std::size_t i = 0; i < candidates.size(); ++i) {
    const auto& a = candidates[i];
    for (std::size_t j = i + 1; j < candidates.size(); ++j) {
      const auto& b = candidates[j];
      if (b.low[0] > a.high[0] + a.tolerance) break;
      if (a.cell == b.cell) continue;
      const auto tolerance = std::min(a.tolerance, b.tolerance);
      if (!boxes_overlap(a, b, tolerance)) continue;
      if (a.curved() || b.curved()) {
        if (!match_child(a, b, tolerance)) match_child(b, a, tolerance);
      } else if (dimension == 2) {
        match_edges(a, b, tolerance);
      } else {
        match_surfaces(a, b, tolerance);
      }
    }
  }
  for (const auto& face : candidates) {
    if (face.connection->mortars.empty()) continue;
    if (dimension == 2) {
      validate_edge(face);
    } else {
      validate_surface(face);
    }
  }
}

}  // namespace oiseau::dg
