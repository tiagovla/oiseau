// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/detail/local_operators.hpp"

#include <algorithm>
#include <utility>

namespace oiseau::dg::solver::detail {
LocalOperators::LocalOperators(const Problem& problem, const Integration& integration,
                               const Space& space, const MaterialMap& materials) {
  AuxiliaryLayout layout(problem, integration);
  for (std::size_t g = 0; g < space.element_groups().size(); ++g) {
    const auto& group = space.element_groups()[g];
    for (auto& [ids, rows] : layout.partition(group)) {
      LocalCompiler compiler(problem, ids);
      auto operations = compiler.compile(group, rows, materials);
      auto mapping = layout.bind(g, std::move(rows), ids);
      // Fuse contiguous cells in bounded runs so the active fields fit in cache.
      std::vector<std::size_t> ends;
      const auto count = mapping.slots.front().rows.size();
      const auto limit = std::max<std::size_t>(1, 512 / group.nodes.shape()[1]);
      std::size_t begin = 0;
      for (std::size_t r = 1; r < count; ++r) {
        if (r - begin == limit || std::ranges::any_of(mapping.slots, [&](const auto& s) {
              return s.width && s.rows[r] != s.rows[r - 1] + 1;
            })) {
          ends.push_back(r);
          begin = r;
        }
      }
      ends.push_back(count);
      m_batches.push_back({.layout = std::move(mapping),
                           .operations = std::move(operations),
                           .run_ends = std::move(ends)});
    }
  }
  m_blocks = std::move(layout.blocks);
}

void LocalOperators::apply(const State& input, State& output) const {
  for (const auto& batch : m_batches) {
    const auto& slots = batch.layout.slots;
    const auto g = batch.layout.group;
    const auto nodes = input.groups[g].shape()[1];
    std::size_t begin = 0;
    for (const auto end : batch.run_ends) {
      const auto count = (end - begin) * nodes;
      for (const auto& op : batch.operations) {
        const auto dst = op.target;
        const auto& out = slots[dst.slot];
        auto* result = dst.slot ? output.auxiliary[out.block].data() : output.groups[g].data();
        result += out.rows[begin] * nodes * out.width + dst.field;
        bool overwrite = dst.slot != 0;
        for (const auto& term : op.terms) {
          const auto src = term.source;
          const auto& in = slots[src.slot];
          const auto* values = src.slot ? input.auxiliary[in.block].data() : input.groups[g].data();
          values += in.rows[begin] * nodes * in.width + src.field;
          const auto* weights = term.samples ? term.samples->data() + begin * nodes : nullptr;
          for (std::size_t n = 0; n < count; ++n) {
            const double scale = weights ? weights[n] * term.coefficient : term.coefficient;
            auto& value = result[n * out.width];
            value = (overwrite ? 0. : value) + scale * values[n * in.width];
          }
          overwrite = false;
        }
        if (overwrite) {
          for (std::size_t n = 0; n < count; ++n) result[n * out.width] = 0.;
        }
      }
      begin = end;
    }
  }
}
}  // namespace oiseau::dg::solver::detail
