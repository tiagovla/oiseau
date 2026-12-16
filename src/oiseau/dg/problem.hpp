// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "oiseau/dg/ade.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/mesh/region.hpp"

namespace oiseau::dg {

/// Physical inputs independent of polynomial order and numerical flux.
/// Each active cell must resolve every symbolic time coefficient. A regional
/// material replaces the default for its cells. Explicit material selections must be disjoint. ADEs
/// may overlap.
///
/// ```cpp
/// const Field e{"E"}, h{"H"};
/// const Parameter eps{"epsilon"}, mu{"mu"};
/// Problem problem(EquationSystem({e, h}, {
///     eps * dt(e) == -dx(h),
///     mu * dt(h) == -dx(e),
/// }));
/// problem.material({{eps, 1.0}, {mu, 1.0}});
/// problem.material(mesh.region("glass"), {{eps, 4.0}, {mu, 1.0}});
/// problem.boundary_state(pec_wall);
/// solver::LinearDG1D simulation(space, problem, {.flux = upwind});
/// ```
class Problem {
 public:
  /// The outward normal has one component per mesh dimension.
  using BoundaryState =
      std::function<void(std::span<const double>, std::span<const double>, std::span<double>)>;
  struct Assignment {
    mesh::Region region;
    Material material;
  };

  /** @brief One independent instance of a local model on a set of mesh cells. */
  struct AuxiliaryAssignment {
    mesh::Region region;  ///< Region name, tag, and cell indices for this model.
    ADE model;            ///< Fields, local dynamics and feedback for this instance.
  };

  explicit Problem(EquationSystem equations) : m_equations(std::move(equations)) {}

  /// Fallback for cells outside all explicit assignments.
  void material(Material value) { m_default = std::move(value); }
  void material(std::vector<std::size_t> cells, Material value) {
    m_assignments.push_back(
        {.region = mesh::Region(0, "", std::move(cells)), .material = std::move(value)});
  }
  void material(const mesh::Region& region, Material value) {
    m_assignments.push_back({.region = region, .material = std::move(value)});
  }

  /**
   * @brief Attach one auxiliary system to a mesh region.
   * @param region Top-dimensional cells on which the model acts.
   * @param model Local equations and contributions to the primary equations.
   * @details Each call creates independent state, including on overlapping regions.
   * Feedback contributions add. The solver validates field and cell references at construction.
   */
  void add(const mesh::Region& region, ADE model) {
    m_auxiliary.push_back({.region = region, .model = std::move(model)});
  }

  /** @brief Return models in registration order. Adding a model can invalidate the span. */
  std::span<const AuxiliaryAssignment> auxiliary() const { return m_auxiliary; }

  void boundary_state(BoundaryState boundary) { m_boundary = std::move(boundary); }

  const EquationSystem& equations() const { return m_equations; }
  const std::optional<Material>& default_material() const { return m_default; }
  std::span<const Assignment> assignments() const { return m_assignments; }
  const BoundaryState& boundary_state() const { return m_boundary; }

 private:
  EquationSystem m_equations;
  std::optional<Material> m_default;
  std::vector<Assignment> m_assignments;
  std::vector<AuxiliaryAssignment> m_auxiliary;
  BoundaryState m_boundary;
};

}  // namespace oiseau::dg
