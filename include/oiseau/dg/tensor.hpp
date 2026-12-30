// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <ostream>
#include <stdexcept>

namespace oiseau::dg {

/// A real symmetric positive-definite material tensor in Cartesian coordinates.
template <std::size_t D>
class Tensor {
  static_assert(D == 2 || D == 3);
  using Matrix = std::array<std::array<double, D>, D>;

 public:
  /// Construct a square tensor from rows.
  Tensor(std::initializer_list<std::initializer_list<double>> rows) {
    if (rows.size() != D) throw std::invalid_argument("Invalid tensor row count");
    std::size_t i = 0;
    for (const auto& row : rows) {
      if (row.size() != D) throw std::invalid_argument("Invalid tensor column count");
      std::ranges::copy(row, m_values[i++].begin());
    }
    validate();
  }

  /// Return the identity tensor.
  static Tensor identity() { return Tensor(); }

  /// Access a row with bounds checking.
  const auto& operator[](std::size_t i) const { return m_values.at(i); }

  /// Write the tensor to a stream.
  friend std::ostream& operator<<(std::ostream& out, const Tensor& tensor) {
    out << '[';
    for (std::size_t i = 0; i < D; ++i) {
      if (i) out << ", ";
      out << '[';
      for (std::size_t j = 0; j < D; ++j) {
        if (j) out << ", ";
        out << tensor[i][j];
      }
      out << ']';
    }
    return out << ']';
  }

 private:
  Tensor() {
    for (std::size_t i = 0; i < D; ++i) m_values[i][i] = 1.0;
  }

  void validate() const {
    // Symmetric elimination must leave a positive pivot on every axis.
    auto a = m_values;
    for (std::size_t k = 0; k < D; ++k) {
      if (!std::isfinite(a[k][k]) || a[k][k] <= 0.0 || !std::isfinite(1.0 / a[k][k])) {
        throw std::invalid_argument("Material tensor must be positive definite");
      }
      for (std::size_t i = k + 1; i < D; ++i) {
        if (!std::isfinite(m_values[i][k]) || m_values[i][k] != m_values[k][i]) {
          throw std::invalid_argument("Material tensor must be finite and symmetric");
        }
        for (std::size_t j = k + 1; j <= i; ++j) {
          a[i][j] -= (a[i][k] / a[k][k]) * a[j][k];
        }
      }
    }
  }

  Matrix m_values{};
};

}  // namespace oiseau::dg
