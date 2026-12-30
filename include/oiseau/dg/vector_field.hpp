// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "oiseau/dg/field.hpp"

namespace oiseau::dg {

/// Ordered Cartesian components that retain their scalar field identities.
template <std::size_t D>
class VectorField {
  static_assert(D == 2 || D == 3);

 public:
  /// Group scalar fields in component order.
  explicit VectorField(std::array<Field, D> components) : m_components(std::move(components)) {
    for (auto it = m_components.begin(); it != m_components.end(); ++it) {
      if (std::any_of(m_components.begin(), it,
                      [it](const Field& field) { return it->same_as(field); })) {
        throw std::invalid_argument("Repeated vector field component: " + it->name());
      }
    }
  }

  /// Use one scalar field per component.
  template <class... Fields>
    requires(sizeof...(Fields) == D)
  explicit VectorField(Fields... fields)
      : VectorField(std::array<Field, D>{std::move(fields)...}) {}

  /// Access a component with bounds checking.
  const Field& operator[](std::size_t i) const { return m_components.at(i); }
  /// Return the ordered scalar fields.
  const std::array<Field, D>& components() const { return m_components; }

 private:
  std::array<Field, D> m_components;
};

template <class... Fields>
VectorField(Fields...) -> VectorField<sizeof...(Fields)>;

}  // namespace oiseau::dg
