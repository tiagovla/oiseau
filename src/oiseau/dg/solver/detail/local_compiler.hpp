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
#include "oiseau/dg/solver/detail/material_map.hpp"
#include "oiseau/dg/space.hpp"

namespace oiseau::dg::solver::detail {

struct LocalReference {
  std::size_t slot{};  // Zero denotes the primary state.
  std::size_t field{};
  bool operator==(const LocalReference&) const = default;
};

/// A sparse matrix row. All sources are current-stage values after compilation.
struct LocalOperation {
  struct Term {
    LocalReference source;
    double coefficient{};
    std::shared_ptr<const std::vector<double>> samples{};
  };
  LocalReference target;
  std::vector<Term> terms{};
};

/// Bind active models and lower their rate dependencies to a sparse local operator.
class LocalCompiler {
 public:
  LocalCompiler(const Problem& problem, std::span<const std::size_t> ids);
  std::vector<LocalOperation> compile(const Space::ElementGroup& group,
                                      std::span<const std::size_t> rows,
                                      const MaterialMap& materials) const;

 private:
  const EquationSystem& m_primary;
  std::vector<const ADE*> m_models;
};
}  // namespace oiseau::dg::solver::detail
