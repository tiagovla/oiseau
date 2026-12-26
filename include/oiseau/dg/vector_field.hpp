// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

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
  explicit VectorField(std::array<Field, D> components) : m_components(std::move(components)) {
    for (std::size_t i = 0; i < D; ++i) {
      for (std::size_t j = 0; j < i; ++j) {
        if (m_components[i].same_as(m_components[j])) {
          throw std::invalid_argument("Repeated vector field component: " + m_components[i].name());
        }
      }
    }
  }

  template <class... Fields>
    requires(sizeof...(Fields) == D)
  explicit VectorField(Fields... fields)
      : VectorField(std::array<Field, D>{std::move(fields)...}) {}

  const Field& operator[](std::size_t i) const { return m_components.at(i); }
  const std::array<Field, D>& components() const { return m_components; }

 private:
  std::array<Field, D> m_components;
};

template <class... Fields>
VectorField(Fields...) -> VectorField<sizeof...(Fields)>;

}  // namespace oiseau::dg
