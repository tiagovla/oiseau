// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <xtensor/containers/xarray.hpp>

namespace oiseau::dg {

/** @brief Coordinates and weights in reference quadrature point order. */
struct QuadratureRule {
  xt::xarray<double> nodes;
  xt::xarray<double> weights;
};

}  // namespace oiseau::dg
