// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <memory>
#include <stdexcept>
#include <xtensor/containers/xarray.hpp>

#include "xtensor/core/xtensor_forward.hpp"

namespace oiseau::dg::nodal {

enum class RefElementType { Line, Triangle, Quadrilateral, Tetrahedron, Hexahedron };

/// Nodal basis and operators on a reference cell.
class RefElement {
 public:
  virtual ~RefElement() = default;

  /// Vandermonde matrix at the interpolation nodes.
  inline const xt::xarray<double>& v() const { return m_v; }
  /// Basis gradients at the interpolation nodes.
  inline const xt::xarray<double>& gv() const { return m_gv; }
  /// Nodal differentiation matrices.
  inline const xt::xarray<double>& d() const { return m_d; }
  /// Interpolation nodes in reference coordinates.
  inline const xt::xarray<double>& r() const { return m_r; }

  /// Compute the reference mass matrix.
  xt::xarray<double> mass() const;
  /// Compute the inverse reference mass matrix.
  xt::xarray<double> inv_mass() const;
  /// Invert the nodal Vandermonde matrix.
  xt::xarray<double> inv_v() const;

  /// Polynomial degree of the basis.
  inline unsigned order() const { return m_order; }
  /// Number of interpolation nodes per cell.
  inline unsigned number_of_nodes() const { return m_np; }
  /// Number of interpolation nodes per face.
  inline unsigned number_of_face_nodes() const { return m_nfp; }

  /// Evaluate the modal basis at the supplied points.
  virtual xt::xarray<double> vandermonde(const xt::xarray<double>&) const = 0;

 protected:
  /// Require a positive polynomial degree.
  explicit RefElement(unsigned order) : m_order(order) {
    if (order == 0) throw std::invalid_argument("Order must be greater than 0");
  }

  unsigned m_order;         ///< Polynomial degree.
  unsigned m_np{};          ///< Nodes per cell.
  unsigned m_nfp{};         ///< Nodes per face.
  xt::xarray<double> m_v;   ///< Nodal Vandermonde matrix.
  xt::xarray<double> m_gv;  ///< Modal gradients at the nodes.
  xt::xarray<double> m_d;   ///< Differentiation operators by axis.
  xt::xarray<double> m_r;   ///< Reference node coordinates.
};

std::shared_ptr<RefElement> get_ref_element(RefElementType type, unsigned order);

}  // namespace oiseau::dg::nodal
