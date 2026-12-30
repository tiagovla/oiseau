// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <map>
#include <span>
#include <utility>
#include <vector>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"

namespace oiseau::dg::solver::detail {

/// One element group restricted to cells sharing the same active assignments.
/// Slot zero denotes primary fields. Other slots follow model order, including
/// stateless models, whose slots are never referenced by a numerical operation.
struct LocalRows {
  std::size_t group{};  ///< Element group index.
  /// Storage mapping for one local state slot.
  struct Slot {
    std::size_t block{};            ///< Index of the backing state block.
    std::size_t width{};            ///< Number of fields per node.
    std::vector<std::size_t> rows;  ///< Storage rows in partition order.
  };
  std::vector<Slot> slots;  ///< Primary slot followed by model slots.
};

/// Partition cells and assign storage independently of the local equations.
class AuxiliaryLayout {
 public:
  /// Ordered list of row or assignment indices.
  using Indices = std::vector<std::size_t>;
  /// Determine active models and allocate their block descriptors.
  AuxiliaryLayout(const Problem& problem, const Integration& integration);
  /// Group cell rows by active model assignments.
  std::map<Indices, Indices> partition(const Space::ElementGroup& group) const;
  /// Map partition rows to primary and auxiliary storage.
  LocalRows bind(std::size_t group, Indices rows, std::span<const std::size_t> ids) const;

  std::vector<AuxiliaryBlock> blocks;  ///< Storage descriptors for active auxiliary fields.

 private:
  const Problem& m_problem;
  bool m_local;
  std::vector<Indices> m_active;
  std::map<std::pair<std::size_t, std::size_t>, std::size_t> m_blocks;
};
}  // namespace oiseau::dg::solver::detail
