// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <type_traits>
#include <vector>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/solver/state.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace oiseau::dg::solver {

/** @brief Face flux sampling used by LinearDG. */
enum class FaceIntegration {
  Quadrature,
  /**
   * @brief Interpolates the flux from aligned face nodes.
   * @details Falls back to quadrature where the nodes do not match. Choose `Quadrature`
   * to integrate nonlinear face fluxes at quadrature points.
   */
  Nodal,
};

/**
 * @brief Explicit strong-form DG solver for constant-coefficient linear first-order systems.
 * @details Equation declarations determine the volume fluxes. The numerical flux and
 * optional boundary ghost-state policy are supplied separately.
 *
 * A `State` stores fields in the order returned by `equations().fields()`.
 * @tparam Dimension Spatial dimension, from 1 to 3.
 */
template <std::size_t Dimension>
class LinearDG {
  static_assert(Dimension >= 1 && Dimension <= 3);

 public:
  using State = solver::State;
  using Normal = std::array<double, Dimension>;
  using InitialCondition =
      std::conditional_t<Dimension == 1, std::function<double(double)>,
                         std::conditional_t<Dimension == 2, std::function<double(double, double)>,
                                            std::function<double(double, double, double)>>>;
  /**
   * @brief Receives the interior trace, outward normal, and writable exterior trace.
   * @details The interior trace comes from the local cell. The exterior trace starts as a copy
   * of the interior trace.
   */
  using BoundaryState =
      std::function<void(std::span<const double>, const Normal&, std::span<double>)>;
  using WaveSpeed = std::function<double(const Normal&)>;
  /**
   * @brief Receives the interior and exterior traces, outward normal, then the interior and
   * exterior normal fluxes.
   * @details The interior trace comes from the local cell. The exterior trace comes from the
   * neighbor or the boundary ghost state. Both physical normal fluxes use the local cell's outward
   * normal.
   */
  using NumericalFlux = std::function<std::vector<double>(
      std::span<const double>, std::span<const double>, const Normal&, std::span<const double>,
      std::span<const double>)>;

  /** @brief Takes the same inputs as NumericalFlux and writes all fields to the output buffer. */
  using InPlaceFlux =
      std::function<void(std::span<const double>, std::span<const double>, const Normal&,
                         std::span<const double>, std::span<const double>, std::span<double>)>;

  struct Policies {
    NumericalFlux numerical_flux{};
    BoundaryState boundary_state{};
    InPlaceFlux flux_into{};
    /**
     * @brief Samples face fluxes directly at aligned nodes on matching cell types and orders.
     * @details Set to `false` to integrate every face by quadrature, for example for a nonlinear
     * flux.
     */
    bool collocate_faces = true;
  };

  /**
   * @brief Constructs a solver from cell orders and solver policies.
   * @details Supply exactly one of `numerical_flux` or `flux_into`. The `Policies` overloads use
   * nodal sampling with quadrature fallback by default. The wave-speed and numerical-flux
   * overloads default to quadrature on every face.
   */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           Policies policies);
  LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations, Policies policies);

  /** @brief Uses the built-in Rusanov flux with the supplied wave-speed bound. */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           WaveSpeed wave_speed, BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses the supplied numerical flux policy. */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           NumericalFlux numerical_flux, BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses an existing space and the built-in Rusanov flux. */
  LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations, WaveSpeed wave_speed,
           BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses an existing space and the supplied numerical flux policy. */
  LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations,
           NumericalFlux numerical_flux, BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  ~LinearDG();

  LinearDG(const LinearDG&) = delete;
  LinearDG& operator=(const LinearDG&) = delete;
  LinearDG(LinearDG&&) noexcept;
  LinearDG& operator=(LinearDG&&) noexcept;

  const Space& space() const;
  const EquationSystem& equations() const;
  /** @brief Builds the local Lax-Friedrichs (Rusanov) numerical flux policy. */
  static NumericalFlux rusanov(WaveSpeed wave_speed);
  State zero_state() const;
  /**
   * @brief Creates a zero state and samples the given scalar field at every DG node.
   * @details Other fields remain zero.
   */
  State initial_state(const Field& field, const InitialCondition& value) const;
  /** @brief Sets one scalar field by sampling its initial condition at every DG node. */
  void set_initial_condition(State& state, const Field& field, const InitialCondition& value) const;
  State rhs(const State& state) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};

/** @brief Solver for intervals. */
using LinearDG1D = LinearDG<1>;
/** @brief Solver for affine triangles and parallelograms. */
using LinearDG2D = LinearDG<2>;
/** @brief Solver for affine tetrahedra and parallelepipeds. */
using LinearDG3D = LinearDG<3>;

}  // namespace oiseau::dg::solver
