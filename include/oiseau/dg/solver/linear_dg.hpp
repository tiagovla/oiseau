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

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/problem.hpp"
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
 * @brief Explicit strong-form DG solver for piecewise-constant linear first-order systems.
 * @details Equation declarations determine the volume fluxes. The numerical flux and
 * optional boundary ghost-state policy are supplied separately.
 *
 * When supplying a Space, keep it and its source mesh alive for the solver lifetime.
 * Orders-based constructors own their Space and borrow the mesh. Do not move or edit
 * borrowed inputs. Callback spans and material references are valid during the call only.
 * A `State` stores fields in the order returned by `equations().fields()`.
 * @tparam Dimension Spatial dimension, from 1 to 3.
 */
template <std::size_t Dimension>
class LinearDG {
  static_assert(Dimension >= 1 && Dimension <= 3);

 public:
  /// Field values grouped by element type and order.
  using State = solver::State;
  /// Face normal in physical coordinates.
  using Normal = std::array<double, Dimension>;
  /// Initial field value as a function of position.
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
  /// Wave speed bound along a face normal.
  using WaveSpeed = std::function<double(const Normal&)>;

  /// Both normal fluxes use the interior normal and exclude symbolic time factors.
  /// Boundary faces expose the interior material on both sides.
  struct FaceSample {
    std::span<const double> interior_trace;        ///< Field values on the local side.
    std::span<const double> exterior_trace;        ///< Neighbor or boundary field values.
    const Normal& outward_normal;                  ///< Unit normal pointing out of the local cell.
    std::span<const double> interior_normal_flux;  ///< Local flux along the outward normal.
    std::span<const double> exterior_normal_flux;  ///< Exterior flux along the same normal.
    const Material& left_material;                 ///< Material in the local cell.
    const Material& right_material;  ///< Neighbor material or local material at a boundary.

    /// Return the outward normal.
    const Normal& normal() const { return outward_normal; }
    /// Return the local material.
    const Material& interior_material() const { return left_material; }
    /// Return the material across the face.
    const Material& exterior_material() const { return right_material; }
    /// Read a local field value.
    double interior(std::size_t field) const { return interior_trace[field]; }
    /// Read an exterior field value.
    double exterior(std::size_t field) const { return exterior_trace[field]; }
    /// Exterior value minus interior value.
    double jump(std::size_t field) const { return exterior(field) - interior(field); }
    /// Arithmetic mean of the two traces.
    double average(std::size_t field) const { return 0.5 * (interior(field) + exterior(field)); }
    /// Read a local normal flux.
    double interior_flux(std::size_t field) const { return interior_normal_flux[field]; }
    /// Read an exterior normal flux.
    double exterior_flux(std::size_t field) const { return exterior_normal_flux[field]; }
    /// Arithmetic mean of the two normal fluxes.
    double average_flux(std::size_t field) const {
      return 0.5 * (interior_flux(field) + exterior_flux(field));
    }
  };
  /// Write one numerical normal flux per field into the supplied output buffer.
  using NumericalFlux = std::function<void(const FaceSample&, std::span<double>)>;

  /// Callbacks and sampling choices for face terms.
  struct Policies {
    NumericalFlux flux{};            ///< Compute the numerical flux at a face sample.
    BoundaryState boundary_state{};  ///< Supply exterior values at domain boundaries.
    /** @brief Face flux sampling. Defaults to quadrature for nonlinear flux accuracy. */
    FaceIntegration face_integration = FaceIntegration::Quadrature;
    /** @brief Couple geometrically matching unmatched faces, including hanging nodes. */
    FaceMatching face_matching = FaceMatching::VertexIds;
  };

  /**
   * @brief Constructs a solver from cell orders and solver policies.
   * @details Supply `flux`. All constructor overloads use quadrature sampling by default.
   */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           Policies policies);
  /// Compile equations on an existing space.
  LinearDG(const Space& space, EquationSystem equations, Policies policies);

  /// Compile the problem for this space. Supply a boundary state in only one place.
  LinearDG(const Space& space, const Problem& problem, Policies policies);
  /// Build a space from cell orders and compile the problem.
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, const Problem& problem,
           Policies policies);

  /** @brief Uses the built-in Rusanov flux with the supplied wave-speed bound. */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           WaveSpeed wave_speed, BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses the supplied numerical flux policy. */
  LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders, EquationSystem equations,
           NumericalFlux numerical_flux, BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses an existing space and the built-in Rusanov flux. */
  LinearDG(const Space& space, EquationSystem equations, WaveSpeed wave_speed,
           BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  /** @brief Uses an existing space and the supplied numerical flux policy. */
  LinearDG(const Space& space, EquationSystem equations, NumericalFlux numerical_flux,
           BoundaryState boundary_state = {},
           FaceIntegration face_integration = FaceIntegration::Quadrature);
  // A borrowed space must have a stable address for the lifetime of the solver.
  LinearDG(const Space&&, EquationSystem, Policies) = delete;
  LinearDG(const Space&&, const Problem&, Policies) = delete;
  LinearDG(const Space&&, EquationSystem, WaveSpeed, BoundaryState = {},
           FaceIntegration = FaceIntegration::Quadrature) = delete;
  LinearDG(const Space&&, EquationSystem, NumericalFlux, BoundaryState = {},
           FaceIntegration = FaceIntegration::Quadrature) = delete;
  ~LinearDG();

  LinearDG(const LinearDG&) = delete;
  LinearDG& operator=(const LinearDG&) = delete;
  /// Transfer solver ownership.
  LinearDG(LinearDG&&) noexcept;
  /// Replace this solver by moving another solver into it.
  LinearDG& operator=(LinearDG&&) noexcept;

  /// Return the space used for assembly.
  const Space& space() const;
  /// Return the compiled equation system.
  const EquationSystem& equations() const;
  /**
   * @brief Return the mapping for each array in State::auxiliary.
   * @details Explicit blocks follow Problem::add order and then space group order.
   * Empty
   * intersections and stateless assignments are omitted. The mapping borrows the solver
   * implementation.
   */
  [[nodiscard]] std::span<const AuxiliaryBlock> auxiliary_blocks() const;
  /** @brief Builds the local Lax-Friedrichs (Rusanov) numerical flux policy. */
  static NumericalFlux rusanov(WaveSpeed wave_speed);
  /// Allocate a zero state with the solver layout.
  [[nodiscard]] State zero_state() const;
  /**
   * @brief Creates a zero state and samples the given scalar field at every DG node.
   * @details Other fields remain zero.
   */
  [[nodiscard]] State initial_state(const Field& field, const InitialCondition& value) const;
  /** @brief Sample a primary field everywhere or an auxiliary field on all its active cells. */
  void set_initial_condition(State& state, const Field& field, const InitialCondition& value) const;
  /// Move-only scratch for this solver. Use a separate workspace for each concurrent or nested
  /// call.
  class Workspace {
   public:
    /// Transfer ownership of the scratch buffers.
    Workspace(Workspace&&) noexcept;
    /// Replace the scratch buffers by moving another workspace into this one.
    Workspace& operator=(Workspace&&) noexcept;
    ~Workspace();

   private:
    friend class LinearDG;
    struct Data;
    explicit Workspace(std::unique_ptr<Data> data);
    std::unique_ptr<Data> m_data;
  };

  /// Buffers grow on first use. Keep the originating solver alive (moving it is safe).
  [[nodiscard]] Workspace make_workspace() const;
  /// Evaluate the residual at a Runge-Kutta stage time. Required for TF/SF sources.
  State rhs(double time, const State& state) const;
  /// Evaluate the residual at the given time using reusable buffers.
  void rhs(double time, const State& input, State& output, Workspace& workspace) const;
  /// Untimed overloads are for source-free problems.
  /// Overwrite a distinct, correctly shaped output. A throwing callback may leave partial output.
  void rhs(const State& input, State& output, Workspace& workspace) const;
  /// Return the residual for a source-free problem.
  State rhs(const State& state) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};

/** @brief Solver for intervals. */
using LinearDG1D = LinearDG<1>;
/** @brief Solver for triangles and quadrilaterals with polynomial geometry. */
using LinearDG2D = LinearDG<2>;
/** @brief Solver for tetrahedra and hexahedra with polynomial geometry. */
using LinearDG3D = LinearDG<3>;

}  // namespace oiseau::dg::solver
