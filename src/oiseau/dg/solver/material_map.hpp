// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/problem.hpp"

namespace oiseau::dg::solver::detail {

/// Resolve region membership and symbolic time factors once, before assembly.
class MaterialMap {
 public:
  /// Resolve regional assignments and cache inverse coefficients.
  MaterialMap(const Problem& problem, const Integration& integration) {
    const auto parameters = problem.equations().time_parameters();
    const bool symbolic =
        std::ranges::any_of(parameters, [](const auto& p) { return p.has_value(); });
    if (!symbolic && problem.assignments().empty() && !problem.default_material()) return;

    const auto cells = integration.cells();
    m_indices.resize(cells.size());
    m_materials.push_back(problem.default_material().value_or(Material{}));
    for (const auto& assignment : problem.assignments()) {
      for (auto index : assignment.region.cells()) {
        if (index >= cells.size() || !cells[index].has_group()) {
          throw std::invalid_argument("Material cell is outside the DG space");
        }
        if (m_indices[index] != 0) {
          throw std::invalid_argument("Overlapping material assignments");
        }
        m_indices[index] = m_materials.size();
      }
      m_materials.push_back(assignment.material);
    }
    if (!symbolic) return;
    if (!problem.default_material()) {
      for (std::size_t i = 0; i < cells.size(); ++i) {
        if (cells[i].has_group() && m_indices[i] == 0) {
          throw std::invalid_argument("Missing material for a DG cell");
        }
      }
    }

    m_inverse.resize(m_materials.size());
    for (std::size_t i = problem.default_material() ? 0 : 1; i < m_materials.size(); ++i) {
      for (const auto& parameter : parameters) {
        m_inverse[i].push_back(parameter ? 1.0 / m_materials[i][*parameter] : 1.0);
      }
    }
  }

  /// Return the material assigned to a mesh cell.
  const Material& at(std::size_t cell) const {
    static const Material empty{};
    return m_indices.empty() ? empty : m_materials[m_indices[cell]];
  }

  /// Return reciprocal time coefficients in field order.
  std::span<const double> inverse(std::size_t cell) const {
    if (m_inverse.empty()) return {};
    return m_inverse[m_indices[cell]];
  }

 private:
  std::vector<std::size_t> m_indices;
  std::vector<Material> m_materials;
  std::vector<std::vector<double>> m_inverse;
};

}  // namespace oiseau::dg::solver::detail
