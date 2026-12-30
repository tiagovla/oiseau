// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "oiseau/dg/ade.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/material_map.hpp"
#include "oiseau/dg/space.hpp"

namespace oiseau::dg::solver::detail {

/// Address of a field in the local state.
struct LocalReference {
  /// State slot, with zero reserved for primary fields.
  std::size_t slot{};   // Zero denotes the primary state.
  std::size_t field{};  ///< Field index within the slot.
  /// Compare both slot and field indices.
  bool operator==(const LocalReference&) const = default;
};

/// A sparse matrix row. All sources are current-stage values after compilation.
struct LocalOperation {
  /// One contribution to a local rate.
  struct Term {
    LocalReference source;  ///< Field read at the current stage.
    double coefficient{};   ///< Constant term multiplier.
    /// Optional spatially varying coefficient samples.
    std::shared_ptr<const std::vector<double>> samples{};
  };
  LocalReference target;      ///< Field whose rate receives the result.
  std::vector<Term> terms{};  ///< Nonzero contributions to the target rate.
};

/// Bind active models and lower their rate dependencies to a sparse local operator.
class LocalCompiler {
 public:
  /// Select the active model assignments.
  LocalCompiler(const Problem& problem, std::span<const std::size_t> ids);
  /// Build local operations for the selected group rows.
  std::vector<LocalOperation> compile(const Space::ElementGroup& group,
                                      std::span<const std::size_t> rows,
                                      const MaterialMap& materials) const;

 private:
  const EquationSystem& m_primary;
  std::vector<const ADE*> m_models;
};
}  // namespace oiseau::dg::solver::detail
