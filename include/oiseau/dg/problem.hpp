// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau/dg/ade.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/tfsf.hpp"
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
  /// Material override for a mesh region.
  struct Assignment {
    mesh::Region region;  ///< Cells receiving the override.
    Material material;    ///< Material used on those cells.
  };

  /** @brief One independent instance of a local model on a set of mesh cells. */
  struct AuxiliaryAssignment {
    mesh::Region region;  ///< Region name, tag, and cell indices for this model.
    ADE model;            ///< Fields, local dynamics and feedback for this instance.
  };

  /// Incident wave and its total-field region.
  struct TFSFAssignment {
    mesh::Region region;     ///< Cells storing the total field.
    IncidentField incident;  ///< Background wave at the interface.
  };

  /// Start a problem with the given equations.
  explicit Problem(EquationSystem equations) : m_equations(std::move(equations)) {}

  /// Fallback for cells outside all explicit assignments.
  void material(Material value) { m_default = std::move(value); }
  /// Assign a material to selected cell indices.
  void material(std::vector<std::size_t> cells, Material value) {
    m_assignments.push_back(
        {.region = mesh::Region(0, "", std::move(cells)), .material = std::move(value)});
  }
  /// Assign a material throughout a region.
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

  /// Register one closed total-field region. The solver resolves its interface on setup.
  void add(const mesh::Region& region, TFSF source) {
    if (m_tfsf) throw std::invalid_argument("Only one TF/SF region is supported");
    m_tfsf.emplace(region, std::move(source.incident));
  }

  /// Return the optional total-field configuration.
  const std::optional<TFSFAssignment>& tfsf() const { return m_tfsf; }

  /// Set the exterior trace callback.
  void boundary_state(BoundaryState boundary) { m_boundary = std::move(boundary); }

  /// Return the governing equations.
  const EquationSystem& equations() const { return m_equations; }
  /// Return the fallback material, if set.
  const std::optional<Material>& default_material() const { return m_default; }
  /// Return the regional material overrides.
  std::span<const Assignment> assignments() const { return m_assignments; }
  /// Return the exterior trace callback.
  const BoundaryState& boundary_state() const { return m_boundary; }

  /** @brief Return a readable summary of equations, material regions, and local models. */
  std::string describe() const {
    std::ostringstream out;
    out << "Primary equations\n";
    for (const auto& equation : m_equations.equations()) {
      out << "  " << format_equation(equation) << '\n';
    }
    if (m_default || !m_assignments.empty()) {
      out << "Materials\n";
      if (m_default) out << "  default: " << format_material(*m_default) << '\n';
      for (const auto& assignment : m_assignments) {
        out << "  " << region_name(assignment.region) << ": "
            << format_material(assignment.material) << '\n';
      }
    }
    for (const auto& assignment : m_auxiliary) {
      out << "ADE on " << region_name(assignment.region) << '\n';
      for (const auto& equation : assignment.model.equations) {
        out << "  " << format_equation(equation) << '\n';
      }
      for (const auto& coupling : assignment.model.couplings) {
        out << "  feeds " << coupling.target.name() << " with "
            << format_expression(coupling.contribution) << '\n';
      }
    }
    if (m_tfsf) {
      out << "TF/SF on " << region_name(m_tfsf->region) << " with incident fields";
      for (const auto& field : m_tfsf->incident.fields) out << ' ' << field.name();
      out << '\n';
    }
    if (m_boundary) out << "Boundary state: custom callback\n";
    return out.str();
  }

 private:
  static std::string region_name(const mesh::Region& region) {
    return region.name().empty() ? "unnamed cells" : region.name();
  }

  static std::string format_material(const Material& material) {
    std::ostringstream out;
    bool first = true;
    const auto append = [&](auto values) {
      for (const auto& [parameter, value] : values) {
        if (!first) out << ", ";
        out << parameter.name() << " = " << value;
        first = false;
      }
    };
    append(material.values());
    append(material.tensor_values<2>());
    append(material.tensor_values<3>());
    return first ? "{}" : out.str();
  }

  static std::string format_expression(const LinearExpression& expression) {
    std::ostringstream out;
    bool first = true;
    for (const auto& term : expression.terms()) {
      if (term.coefficient == 0.) continue;
      const bool negative = term.coefficient < 0.;
      if (first) {
        if (negative) out << '-';
      } else {
        out << (negative ? " - " : " + ");
      }
      const auto magnitude = std::abs(term.coefficient);
      bool factor = false;
      if (magnitude != 1. || (term.parameter && term.weight)) {
        out << magnitude;
        factor = true;
      }
      if (term.parameter) {
        if (factor) out << '*';
        out << term.parameter->name();
        factor = true;
      }
      if (term.weight) {
        if (factor) out << '*';
        out << "c(x)";
        factor = true;
      }
      if (factor) out << '*';
      switch (term.derivative) {
      case Derivative::Time:
        out << "∂t(";
        break;
      case Derivative::X:
        out << "∂x(";
        break;
      case Derivative::Y:
        out << "∂y(";
        break;
      case Derivative::Z:
        out << "∂z(";
        break;
      case Derivative::Value:
        break;
      }
      out << term.field.name();
      if (term.derivative != Derivative::Value) out << ')';
      first = false;
    }
    return first ? "0" : out.str();
  }

  static std::string format_equation(const Equation& equation) {
    std::ostringstream out;
    bool first = true;
    for (const auto& term : equation.terms) {
      if (term.coefficient == 0.) continue;
      const bool negative = term.coefficient < 0.;
      if (first) {
        if (negative) out << '-';
      } else {
        out << (negative ? " - " : " + ");
      }
      const auto magnitude = std::abs(term.coefficient);
      bool factor = magnitude != 1.;
      if (factor) out << magnitude;
      if (term.parameter) {
        if (factor) out << '*';
        out << term.parameter->name();
        factor = true;
      }
      if (term.weight) {
        if (factor) out << '*';
        out << "c(x)";
        factor = true;
      }
      if (factor) out << '*';
      switch (term.derivative) {
      case Derivative::Time:
        out << "∂t(" << term.field.name() << ')';
        break;
      case Derivative::X:
        out << "∂x(" << term.field.name() << ')';
        break;
      case Derivative::Y:
        out << "∂y(" << term.field.name() << ')';
        break;
      case Derivative::Z:
        out << "∂z(" << term.field.name() << ')';
        break;
      case Derivative::Value:
        out << term.field.name();
        break;
      }
      first = false;
    }
    if (first) out << '0';
    out << " = 0";
    return out.str();
  }

  EquationSystem m_equations;
  std::optional<Material> m_default;
  std::vector<Assignment> m_assignments;
  std::vector<AuxiliaryAssignment> m_auxiliary;
  std::optional<TFSFAssignment> m_tfsf;
  BoundaryState m_boundary;
};

}  // namespace oiseau::dg
