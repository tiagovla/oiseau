// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <xtensor/core/xtensor_forward.hpp>

#include "oiseau/dg/nodal/ref_element.hpp"

namespace oiseau::dg::nodal {

/// Tensor-product basis on the reference hexahedron.
class RefHexahedron : public RefElement {
 public:
  /// Build the element for the given polynomial degree.
  explicit RefHexahedron(unsigned order);
  /// Evaluate one basis mode at reference points.
  static xt::xarray<double> basis_function(const xt::xarray<double>& rst, int i, int j, int k);
  /// Evaluate the reference gradient of one basis mode.
  static xt::xarray<double> grad_basis_function(const xt::xarray<double>& rst, int i, int j, int k);

 private:
  xt::xarray<double> vandermonde(const xt::xarray<double>& rst) const override;
  xt::xarray<double> grad_vandermonde(const xt::xarray<double>& rst) const;
  static xt::xarray<double> grad_operator(const xt::xarray<double>& v,
                                          const xt::xarray<double>& gv);
};

namespace detail {

xt::xarray<double> generate_hexahedron_nodes(unsigned order);

}
}  // namespace oiseau::dg::nodal
