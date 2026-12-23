// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <xtensor/containers/xarray.hpp>

#include "oiseau/mesh/cell.hpp"

namespace oiseau::dg::detail {

/** @brief Coordinates and weights in reference quadrature point order. */
struct QuadratureRule {
  xt::xarray<double> nodes;
  xt::xarray<double> weights;
};

using FacePermutation = std::array<std::size_t, 4>;

inline std::array<double, 2> face_coordinates(std::size_t corners, const xt::xarray<double>& nodes,
                                              std::size_t q) {
  if (corners == 1) return {};
  if (corners == 2) return {nodes(q), 0.0};
  return {nodes(q, 0), nodes(q, 1)};
}

QuadratureRule make_volume_quadrature(mesh::CellKind kind, int degree);
QuadratureRule make_face_quadrature(mesh::CellKind face_kind, unsigned order);
std::array<double, 4> corner_weights(std::size_t corners, const xt::xarray<double>& nodes,
                                     std::size_t q);
xt::xarray<double> face_points(std::span<const std::array<double, 3>> cell_vertices,
                               std::span<const int> face_vertices, std::size_t dimension,
                               const FacePermutation& permutation,
                               const xt::xarray<double>& face_nodes);

}  // namespace oiseau::dg::detail
