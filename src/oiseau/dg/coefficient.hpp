// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <concepts>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>

#include "oiseau/dg/material.hpp"

namespace oiseau::dg {
/// Spatial or material multiplier sampled on physical nodes during solver construction.
/// Coordinate callbacks must match the space dimension and return finite values.
class Coefficient {
 public:
  /// Physical coordinates borrowed for one callback.
  using Point = std::span<const double>;
  /// Accept a coordinate callback or a function of Point and Material.
  template <class F>
    requires(std::invocable<F, double> || std::invocable<F, double, double> ||
             std::invocable<F, double, double, double> || std::invocable<F, Point, const Material&>)
  explicit Coefficient(F f)
      : m_value(std::make_shared<const Callback>(
            [f = std::move(f)](Point x, const Material& m) -> double {
              if constexpr (std::invocable<F, Point, const Material&>) return f(x, m);
              if constexpr (std::invocable<F, double>) {
                if (x.size() == 1) return f(x[0]);
              }
              if constexpr (std::invocable<F, double, double>) {
                if (x.size() == 2) return f(x[0], x[1]);
              }
              if constexpr (std::invocable<F, double, double, double>) {
                if (x.size() == 3) return f(x[0], x[1], x[2]);
              }
              throw std::invalid_argument("Coefficient dimension mismatch");
            })) {}
  /// Read a parameter from the material assigned to each cell.
  explicit Coefficient(Parameter p)
      : Coefficient([p = std::move(p)](Point, const Material& m) { return m[p]; }) {}
  /// Evaluate the coefficient during assembly.
  double operator()(Point x, const Material& m) const { return (*m_value)(x, m); }

  /// Copies of a coefficient share one set of samples within a node batch.
  bool same_as(const Coefficient& other) const { return m_value == other.m_value; }

 private:
  using Callback = std::function<double(Point, const Material&)>;
  std::shared_ptr<const Callback> m_value;
};

inline Coefficient operator*(Coefficient a, Coefficient b) {
  return Coefficient{[a = std::move(a), b = std::move(b)](Coefficient::Point x, const Material& m) {
    return a(x, m) * b(x, m);
  }};
}
inline Coefficient operator+(Coefficient a, Coefficient b) {
  return Coefficient{[a = std::move(a), b = std::move(b)](Coefficient::Point x, const Material& m) {
    return a(x, m) + b(x, m);
  }};
}
inline Coefficient operator-(Coefficient a) {
  return Coefficient{
      [a = std::move(a)](Coefficient::Point x, const Material& m) { return -a(x, m); }};
}
inline Coefficient operator-(Coefficient a, Coefficient b) {
  return std::move(a) + (-std::move(b));
}
inline Coefficient operator*(double scale, Coefficient a) {
  return Coefficient{[scale, a = std::move(a)](Coefficient::Point x, const Material& m) {
    return scale * a(x, m);
  }};
}
inline Coefficient operator*(Coefficient a, Parameter p) {
  return std::move(a) * Coefficient(std::move(p));
}
}  // namespace oiseau::dg
