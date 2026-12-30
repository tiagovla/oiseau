// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <span>
#include <unordered_map>
#include <vector>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/solver/material_map.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/dg/tfsf.hpp"

namespace oiseau::dg::solver::detail {

/// Compiled in the solver, whose integration rules have stable addresses.
class IncidentSource {
 public:
  /// Incident correction on one interface patch.
  struct Patch {
    double sign{};  ///< Sign of the incident contribution to the exterior trace.
    /// Physical positions in face sample order.
    std::vector<double> points;  // [sample, physical coordinate]
  };

  /// Locate the interface and prepare incident sample points.
  IncidentSource(const Problem& problem, const Space& space, const Integration& integration,
                 const MaterialMap& materials, bool nodal);

  /// Return null for faces outside the interface.
  const Patch* find_patch(const Integration::FaceRule& face) const {
    const auto found = m_patches.find(&face);
    return found == m_patches.end() ? nullptr : &found->second;
  }

  /// Adjust the exterior trace at one stage time and sample.
  void correct(const Patch& patch, std::size_t sample, double time, std::span<double> exterior,
               std::span<double> buffer) const;

 private:
  IncidentField m_incident;
  std::vector<std::size_t> m_indices;
  std::unordered_map<const Integration::FaceRule*, Patch> m_patches;
};

}  // namespace oiseau::dg::solver::detail
