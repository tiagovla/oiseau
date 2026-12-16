// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cmath>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau/dg/field.hpp"

namespace oiseau::dg {

/// A coefficient shared by one or more time derivatives. Copies retain identity like Field.
class Parameter {
 public:
  explicit Parameter(std::string name) : m_key(std::move(name)) {}
  const std::string& name() const { return m_key.name(); }
  bool same_as(const Parameter& other) const { return m_key.same_as(other.m_key); }

 private:
  Field m_key;
};

/// Constant parameter values on a set of cells.
class Material {
 public:
  Material(std::initializer_list<std::pair<Parameter, double>> values) {
    for (const auto& [parameter, value] : values) {
      if (!std::isfinite(value) || value <= 0.0 || !std::isfinite(1.0 / value)) {
        throw std::invalid_argument("Invalid material coefficient: " + parameter.name());
      }
      if (find(parameter)) {
        throw std::invalid_argument("Repeated material parameter: " + parameter.name());
      }
      m_values.emplace_back(parameter, value);
    }
  }

  double operator[](const Parameter& parameter) const {
    if (const auto* value = find(parameter)) return *value;
    throw std::invalid_argument("Missing material parameter: " + parameter.name());
  }

  std::span<const std::pair<Parameter, double>> values() const { return m_values; }

 private:
  const double* find(const Parameter& parameter) const {
    for (const auto& [key, value] : m_values) {
      if (key.same_as(parameter)) return &value;
    }
    return nullptr;
  }

  std::vector<std::pair<Parameter, double>> m_values;
};

}  // namespace oiseau::dg
