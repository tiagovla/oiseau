// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <utility>

namespace oiseau::dg::detail {

using FacePoint = std::array<double, 3>;

inline std::array<double, 4> face_weights(std::size_t corners, std::array<double, 2> uv) {
  if (corners == 1) return {1, 0, 0, 0};
  const auto u = 0.5 * (1 + uv[0]), v = 0.5 * (1 + uv[1]);
  if (corners == 2) return {1 - u, u, 0, 0};
  if (corners == 3) return {1 - u - v, u, v, 0};
  return {(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v};
}

// Derivatives of the linear triangle or bilinear quadrilateral in cyclic corner order.
inline std::pair<FacePoint, FacePoint> face_tangents(std::span<const FacePoint> vertices, double u,
                                                     double v) {
  FacePoint du{}, dv{};
  for (std::size_t i = 0; i < 3; ++i) {
    du[i] = 0.5 * (vertices[1][i] - vertices[0][i]);
    dv[i] = 0.5 * (vertices.back()[i] - vertices[0][i]);
    if (vertices.size() == 4) {
      const double mixed = 0.25 * (vertices[2][i] - vertices[3][i] - 2.0 * du[i]);
      du[i] += (1.0 + v) * mixed;
      dv[i] += (1.0 + u) * mixed;
    }
  }
  return {du, dv};
}

inline FacePoint face_area_vector(std::span<const FacePoint> vertices, double u, double v) {
  const auto [a, b] = face_tangents(vertices, u, v);
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

}  // namespace oiseau::dg::detail
