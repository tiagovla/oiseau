// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/mesh/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace oiseau::mesh;

Geometry::Geometry() = default;
Geometry::~Geometry() = default;
std::span<double> Geometry::x() { return m_x; };
std::span<const double> Geometry::x() const { return m_x; };
std::span<double> Geometry::x_at(std::size_t pos) { return {&m_x[pos * m_dim], m_dim}; };
Geometry::Geometry(std::vector<double>&& x, unsigned dim,
                   std::vector<std::vector<std::size_t>> cell_nodes)
    : m_x(std::move(x)), m_dim(dim), m_cell_nodes(std::move(cell_nodes)) {
  const auto count = dim == 0 ? 0 : m_x.size() / dim;
  if (std::ranges::any_of(m_cell_nodes | std::views::join,
                          [count](auto node) { return node >= count; })) {
    throw std::out_of_range("Invalid geometry node index");
  }
}

Geometry::Geometry(std::initializer_list<std::initializer_list<double>> points) {
  const auto dimension = points.size() == 0 ? 0 : points.begin()->size();
  if (dimension == 0 || !std::in_range<unsigned>(dimension)) {
    throw std::invalid_argument("Geometry requires a positive, representable coordinate dimension");
  }
  m_dim = static_cast<unsigned>(dimension);
  for (const auto& point : points) {
    if (point.size() != dimension) {
      throw std::invalid_argument("Geometry points must all have the same coordinate dimension");
    }
    // manylinux's libstdc++ lacks the C++23 insert_range overload.
    m_x.insert(m_x.end(), point.begin(), point.end());
  }
}

unsigned Geometry::dim() const { return m_dim; };
