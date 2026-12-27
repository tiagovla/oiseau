// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/utils/integration.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/containers/xadapt.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xeval.hpp>
#include <xtensor/core/xmath.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/generators/xbuilder.hpp>
#include <xtensor/io/xio.hpp>
#include <xtensor/misc/xcomplex.hpp>
#include <xtensor/misc/xmanipulation.hpp>
#include <xtensor/misc/xpad.hpp>
#include <xtensor/misc/xsort.hpp>
#include <xtensor/views/xslice.hpp>
#include <xtensor/views/xstrided_view.hpp>
#include <xtensor/views/xview.hpp>

#include "oiseau/utils/triangle_cubature.hpp"

namespace oiseau::utils::integration {

std::pair<xt::xarray<double>, xt::xarray<double>> triangle_cubature(int order) {
  if (order <= 0) {
    throw std::out_of_range("triangle_cubature: order must be a positive integer, but got " +
                            std::to_string(order));
  }
  if (static_cast<std::size_t>(order) <= detail::TRIANGLE_CUBATURE_RULES.size()) {
    const auto& rule = detail::TRIANGLE_CUBATURE_RULES[static_cast<std::size_t>(order - 1)];
    const auto count = rule.weights.size();
    return std::pair{xt::adapt(rule.nodes.data(), {count, std::size_t{2}}),
                     xt::adapt(rule.weights.data(), {count})};
  }

  // The mapped Gauss rules must cover degree order in each coordinate.
  const int nodes_per_axis = order / 2 + 1;
  auto [cubA, cubWA] = jacobi_gq(nodes_per_axis - 1, 0, 0);
  auto [cubB, cubWB] = jacobi_gq(nodes_per_axis - 1, 1, 0);
  auto r0 = xt::reshape_view(xt::tile(cubA, {nodes_per_axis}), {nodes_per_axis, nodes_per_axis});
  auto r1 = xt::transpose(
      xt::reshape_view(xt::tile(cubB, {nodes_per_axis}), {nodes_per_axis, nodes_per_axis}));
  xt::xarray<double> cubR = xt::flatten(xt::eval((0.5 * ((1.0 + r0) * (1.0 - r1)) - 1.0)));
  xt::xarray<double> cubS = xt::flatten(xt::eval(r1));
  xt::xarray<double> nodes = xt::stack(xt::xtuple(cubR, cubS), 1);
  xt::xarray<double> weights = 0.5 * xt::flatten(xt::linalg::outer(cubWB, cubWA));
  return std::pair{nodes, weights};
}

std::pair<xt::xarray<double>, xt::xarray<double>> quadrature(int order) {
  if (order <= 0) {
    throw std::out_of_range("quadrature: n must be a positive integer, but got " +
                            std::to_string(order));
  }
  // An n-point Gauss-Legendre rule is exact through degree 2*n - 1.
  const int n = order / 2 + 1;

  // Recurrence coefficients for Legendre polynomials
  xt::xarray<double> a = xt::zeros<double>({n});
  xt::xarray<double> b = xt::zeros<double>({n - 1});
  for (int i = 1; i < n; ++i) {
    b[i - 1] = static_cast<double>(i) / std::sqrt(4.0 * i * i - 1.0);
  }

  // Jacobi matrix construction
  xt::xarray<double> J = xt::zeros<double>({n, n});
  for (int i = 0; i < n; ++i) {
    J(i, i) = a[i];
    if (i < n - 1) {
      J(i, i + 1) = b[i];
      J(i + 1, i) = b[i];
    }
  }

  // Solve eigenvalue problem
  auto eig_result = xt::linalg::eig(J);
  xt::xarray<double> eigenvalues = xt::real(std::get<0>(eig_result));
  xt::xarray<double> eigenvectors = xt::real(std::get<1>(eig_result));
  xt::xarray<std::size_t> sorted_indices = xt::argsort(eigenvalues);

  xt::xarray<double> nodes = xt::view(eigenvalues, xt::keep(sorted_indices));
  xt::xarray<double> sorted_vectors = xt::view(eigenvectors, xt::all(), xt::keep(sorted_indices));

  // // Weights are 2 * (first row of eigenvectors)^2
  xt::xarray<double> weights = 2.0 * xt::square(xt::row(sorted_vectors, 0));

  return std::make_pair(nodes, weights);
}

std::pair<xt::xarray<double>, xt::xarray<double>> jacobi_gq(unsigned n, double alpha, double beta) {
  if (n == 0) {
    xt::xarray<double> x = {(alpha - beta) / (alpha + beta + 2)};
    xt::xarray<double> w = {2};
    return make_pair(std::move(x), std::move(w));
  }
  xt::xarray<double> h1 = 2 * xt::linspace<double>(0, n, n + 1) + alpha + beta;
  auto h1s = xt::view(h1, xt::range(0, n));
  auto lins = xt::arange<double>(1, n + 1);
  xt::xarray<double> m =
      xt::diag(-1.0 / 2.0 * (std::pow(alpha, 2) - std::pow(beta, 2)) / (h1 + 2) / h1) +
      xt::diag(2. / (h1s + 2) *
                   xt::sqrt(lins * (lins + alpha + beta) * (lins + alpha) * (lins + beta) /
                            (h1s + 1) / (h1s + 3)),
               1);
  if (alpha + beta == 0) m(0, 0) = 0;
  m += xt::transpose(m);
  auto [d, v] = xt::linalg::eigh(m);
  double cte = std::pow(2, (alpha + beta + 1)) / (alpha + beta + 1) * std::tgamma(alpha + 1) *
               std::tgamma(beta + 1) / std::tgamma(alpha + beta + 1);
  xt::xarray<double> w = cte * xt::square(xt::view(v, 0, xt::all())), x = d;
  return {x, w};
}

xt::xarray<double> jacobi_gl(unsigned n, double alpha, double beta) {
  if (n == 1) {
    return xt::xarray<double>{-1.0, 1.0};
  }
  auto [x, _] = jacobi_gq(n - 2, alpha + 1.0, beta + 1.0);
  return xt::concatenate(xt::xtuple(-xt::ones<double>({1}), x, xt::ones<double>({1})));
}

}  // namespace oiseau::utils::integration
