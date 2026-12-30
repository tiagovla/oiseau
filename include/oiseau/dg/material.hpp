// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "oiseau/dg/field.hpp"
#include "oiseau/dg/tensor.hpp"

namespace oiseau::dg {

/// A coefficient shared by one or more time derivatives. Copies retain identity like Field.
class Parameter {
 public:
  /// Create a distinct scalar parameter.
  explicit Parameter(std::string name) : m_key(std::move(name)) {}
  /// Return the parameter name.
  const std::string& name() const { return m_key.name(); }
  /// Compare parameter identities.
  bool same_as(const Parameter& other) const { return m_key.same_as(other.m_key); }

 private:
  Field m_key;
};

/// Handle for a material tensor. Copies identify the same parameter.
template <std::size_t D>
class TensorParameter {
  static_assert(D == 2 || D == 3);

 public:
  /// Create a distinct tensor parameter.
  explicit TensorParameter(std::string name) : m_key(std::move(name)) {}
  /// Return the parameter name.
  const std::string& name() const { return m_key.name(); }
  /// Compare parameter identities.
  bool same_as(const TensorParameter& other) const { return m_key.same_as(other.m_key); }

 private:
  Field m_key;
};

/// Constant parameter values on a set of cells.
class Material {
  using Scalar = std::pair<Parameter, double>;
  template <std::size_t D>
  using TensorValue = std::pair<TensorParameter<D>, Tensor<D>>;

 public:
  /// One scalar or tensor material binding.
  struct Entry {
    /// Bind a scalar value to its parameter.
    Entry(Parameter key, double value) : data(Scalar{std::move(key), value}) {}
    /// Wrap an existing scalar binding.
    explicit Entry(Scalar value) : data(std::move(value)) {}
    /// Bind a tensor of matching dimension.
    template <std::size_t D>
    Entry(TensorParameter<D> key, std::type_identity_t<Tensor<D>> value)
        : data(TensorValue<D>{std::move(key), std::move(value)}) {}

    /// Parameter and value stored together.
    std::variant<Scalar, TensorValue<2>, TensorValue<3>> data;
  };

  /// Collect scalar and tensor bindings.
  Material(std::initializer_list<Entry> values) {
    for (const auto& entry : values) {
      std::visit([this](const auto& pair) { insert(pair); }, entry.data);
    }
  }

  /// Collect scalar bindings.
  template <std::same_as<Scalar> T>
  Material(std::initializer_list<T> values) {
    for (const auto& pair : values) insert(pair);
  }

  /// Look up a scalar by parameter identity.
  double operator[](const Parameter& parameter) const { return lookup<Scalar>(parameter); }

  /// Look up a tensor by parameter identity.
  template <std::size_t D>
  const Tensor<D>& operator[](const TensorParameter<D>& parameter) const {
    return lookup<TensorValue<D>>(parameter);
  }

  /// Return all scalar bindings.
  std::span<const Scalar> values() const { return std::get<std::vector<Scalar>>(m_values); }

  /// Return tensor bindings of dimension `D`.
  template <std::size_t D>
  std::span<const TensorValue<D>> tensor_values() const {
    return std::get<std::vector<TensorValue<D>>>(m_values);
  }

 private:
  template <class Pair>
  void insert(const Pair& pair) {
    const auto& [parameter, value] = pair;
    if constexpr (std::same_as<Pair, Scalar>) {
      if (!std::isfinite(value) || value <= 0.0 || !std::isfinite(1.0 / value)) {
        throw std::invalid_argument("Invalid material coefficient: " + parameter.name());
      }
    }
    if (find<Pair>(parameter)) {
      throw std::invalid_argument("Repeated material parameter: " + parameter.name());
    }
    std::get<std::vector<Pair>>(m_values).push_back(pair);
  }

  template <class Pair>
  const typename Pair::second_type* find(const typename Pair::first_type& parameter) const {
    for (const auto& [key, value] : std::get<std::vector<Pair>>(m_values)) {
      if (key.same_as(parameter)) return &value;
    }
    return nullptr;
  }

  template <class Pair>
  const typename Pair::second_type& lookup(const typename Pair::first_type& parameter) const {
    if (const auto* value = find<Pair>(parameter)) return *value;
    throw std::invalid_argument("Missing material parameter: " + parameter.name());
  }

  std::tuple<std::vector<Scalar>, std::vector<TensorValue<2>>, std::vector<TensorValue<3>>>
      m_values;
};

}  // namespace oiseau::dg
