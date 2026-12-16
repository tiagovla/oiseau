// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/detail/auxiliary_layout.hpp"
#include "oiseau/dg/solver/detail/local_compiler.hpp"
#include "oiseau/dg/solver/detail/material_map.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"

namespace oiseau::dg::solver::detail {

/// Sparse node-local contributions, independent of the spatial differentiation matrices.
class LocalOperators {
 public:
  /// @brief Resolve region rows and compile all local equations once per solver.
  LocalOperators(const Problem& problem, const Integration& integration, const Space& space,
                 const MaterialMap& materials);
  /// @brief Return the active blocks used by StateLayout.
  std::span<const AuxiliaryBlock> blocks() const { return m_blocks; }
  /// @brief Overwrite auxiliary rates and accumulate feedback before primary material scaling.
  void apply(const State& input, State& output) const;

 private:
  struct Batch {
    LocalRows layout;
    std::vector<LocalOperation> operations;
    std::vector<std::size_t> run_ends;
  };
  std::vector<Batch> m_batches;
  std::vector<AuxiliaryBlock> m_blocks;
};
}  // namespace oiseau::dg::solver::detail
