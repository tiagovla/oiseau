// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/solver/material_map.hpp"
#include "oiseau/utils/logging.hpp"

namespace oiseau::dg::solver::detail {

/// Reusable storage for one numerical flux evaluation.
struct FaceScratch {
  /// Allocate per-field buffers once for reuse across all face samples.
  explicit FaceScratch(std::size_t fields)
      : interior_trace(fields),
        exterior_trace(fields),
        interior_normal_flux(fields),
        exterior_normal_flux(fields),
        correction(fields) {}

  std::vector<double> interior_trace;        ///< Local field samples.
  std::vector<double> exterior_trace;        ///< Neighbor or boundary field samples.
  std::vector<double> interior_normal_flux;  ///< Local flux along the outward normal.
  std::vector<double> exterior_normal_flux;  ///< Exterior flux along the local normal.
  std::vector<double> correction;            ///< Numerical flux minus local normal flux.
};

/// Evaluate linear fluxes in physical and reference coordinates.
template <std::size_t Dimension, typename Policies>
class LinearFlux {
 public:
  /// Data for projecting both traces onto one face normal.
  struct FaceFluxOperators {
    std::array<double, Dimension> normal{};       ///< Outward normal of the local cell.
    const Material* interior_material = nullptr;  ///< Material on the local side.
    const Material* exterior_material = nullptr;  ///< Material across the face.
    /// Normal flux coefficients in equation-major order.
    std::vector<double> normal_flux_matrix;  // [equation, field]
  };

  /// Compile flux coefficients and bind the face policies.
  LinearFlux(const EquationSystem& equations, const Integration& integration,
             const Policies& policies, const MaterialMap& materials)
      : m_policies(policies) {
    validate_solver_inputs(equations);
    initialize_flux_matrices(equations);
    initialize_normal_flux_operators(integration, equations.fields().size(), materials);
  }

  /// Return the face operators for a mesh cell.
  std::span<const FaceFluxOperators> face_operators(std::size_t cell) const {
    return m_faces[cell];
  }

  /// Evaluate the physical flux vector at one node.
  std::array<double, Dimension> physical_flux_at_node(const double* node_values, std::size_t fields,
                                                      std::size_t equation) const {
    std::array<double, Dimension> physical_flux{};
    for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
      for (std::size_t field = 0; field < fields; ++field) {
        physical_flux[physical_axis] +=
            m_flux_matrices[physical_axis][equation][field] * node_values[field];
      }
    }
    return physical_flux;
  }

  /// Compute the physical flux for one equation and map it to reference coordinates.
  std::array<double, Dimension> reference_flux_at_node(
      const double* node_values, std::size_t fields, std::size_t equation,
      const std::array<double, 9>& inverse_jacobian) const {
    const auto physical_flux = physical_flux_at_node(node_values, fields, equation);
    std::array<double, Dimension> reference_flux{};
    for (std::size_t reference_axis = 0; reference_axis < Dimension; ++reference_axis) {
      for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
        reference_flux[reference_axis] +=
            inverse_jacobian[reference_axis * 3 + physical_axis] * physical_flux[physical_axis];
      }
    }
    return reference_flux;
  }

  /// Use the local outward normal for both traces, then subtract the interior normal flux from
  /// the numerical flux.
  void set_face_flux_correction(const FaceFluxOperators& operators,
                                std::span<const double> interior_trace,
                                std::span<const double> exterior_trace,
                                FaceScratch& scratch) const {
    const auto fields = interior_trace.size();
    for (std::size_t equation = 0; equation < fields; ++equation) {
      const auto* normal_matrix = operators.normal_flux_matrix.data() + equation * fields;
      double interior_flux = 0.0;
      double exterior_flux = 0.0;
      for (std::size_t field = 0; field < fields; ++field) {
        interior_flux += normal_matrix[field] * interior_trace[field];
        exterior_flux += normal_matrix[field] * exterior_trace[field];
      }
      scratch.interior_normal_flux[equation] = interior_flux;
      scratch.exterior_normal_flux[equation] = exterior_flux;
    }
    m_policies.flux(
        {interior_trace, exterior_trace, operators.normal, scratch.interior_normal_flux,
         scratch.exterior_normal_flux, *operators.interior_material, *operators.exterior_material},
        scratch.correction);
    for (std::size_t equation = 0; equation < fields; ++equation) {
      scratch.correction[equation] -= scratch.interior_normal_flux[equation];
    }
  }

 private:
  // Require one flux policy and reject nonzero derivatives along missing axes.
  void validate_solver_inputs(const EquationSystem& equations) const {
    if (!m_policies.flux) {
      throw std::invalid_argument("LinearDG requires a numerical flux");
    }

    if constexpr (Dimension < 3) {
      if (std::ranges::any_of(equations.equations(), [](const Equation& equation) {
            return std::ranges::any_of(equation.terms, [](const LinearTerm& term) {
              const auto unsupported = term.derivative == Derivative::Z ||
                                       (Dimension == 1 && term.derivative == Derivative::Y);
              return unsupported && term.coefficient != 0.0;
            });
          })) {
        throw std::invalid_argument("Equation derivative exceeds the LinearDG mesh dimension");
      }
    }
  }

  // Build one matrix per physical axis mapping field values to fluxes in equation order.
  void initialize_flux_matrices(const EquationSystem& equations) {
    const auto fields = equations.fields();
    LOG_DEBUG("Assembling {}D linear DG flux matrices for {} fields", Dimension, fields.size());
    for (auto& matrix : m_flux_matrices) {
      matrix.assign(fields.size(), std::vector<double>(fields.size(), 0.0));
    }
    constexpr std::array directions = {Derivative::X, Derivative::Y, Derivative::Z};
    for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
      for (std::size_t equation = 0; equation < fields.size(); ++equation) {
        for (std::size_t field = 0; field < fields.size(); ++field) {
          m_flux_matrices[physical_axis][equation][field] = equations.flux_coefficient(
              fields[equation], directions[physical_axis], fields[field]);
        }
      }
    }
  }

  // Project the directional flux matrices onto the outward normal of this face.
  void initialize_normal_flux_matrix(FaceFluxOperators& face, std::size_t fields) const {
    face.normal_flux_matrix.resize(fields * fields);
    for (std::size_t equation = 0; equation < fields; ++equation) {
      for (std::size_t field = 0; field < fields; ++field) {
        for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
          face.normal_flux_matrix[equation * fields + field] +=
              face.normal[physical_axis] * m_flux_matrices[physical_axis][equation][field];
        }
      }
    }
  }

  // Cache normals and flux matrices in the same cell and face order as the integration rules.
  void initialize_normal_flux_operators(const Integration& integration, std::size_t fields,
                                        const MaterialMap& materials) {
    LOG_DEBUG("Precomputing DG normal flux operators");
    m_faces.reserve(integration.cells().size());
    for (const auto& cell_rule : integration.cells()) {
      const auto index = m_faces.size();
      auto& cell = m_faces.emplace_back();
      if (!cell_rule.has_group()) continue;

      cell.reserve(cell_rule.face_rules().size());
      for (const auto& face_rule : cell_rule.face_rules()) {
        for (std::size_t q = 0; q < face_rule.normal_count(); ++q) {
          auto& face = cell.emplace_back();
          face.interior_material = &materials.at(index);
          face.exterior_material =
              &materials.at(face_rule.is_boundary() ? index : face_rule.neighbor_cell);
          std::copy_n(face_rule.normal(q).begin(), Dimension, face.normal.begin());
          initialize_normal_flux_matrix(face, fields);
        }
      }
    }
  }

  const Policies& m_policies;
  std::array<std::vector<std::vector<double>>, Dimension> m_flux_matrices;
  std::vector<std::vector<FaceFluxOperators>> m_faces;
};

}  // namespace oiseau::dg::solver::detail
