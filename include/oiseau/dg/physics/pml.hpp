// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include "oiseau/dg/ade.hpp"
#include "oiseau/dg/coefficient.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/physics/dispersion.hpp"

namespace oiseau::dg::physics {
/// In-plane components in x, y order.
using FieldPair = std::array<Field, 2>;
/// Cartesian components in x, y, z order.
using FieldTriple = std::array<Field, 3>;

/**
 * @brief Cartesian unsplit UPML with polynomial grading outside an interior box.
 * @details Use the same length units as the mesh. Each axis ramps from zero at the
 * box to sigma_max at thickness, then stays constant. Only selected cells participate.
 * The field time coefficients supply instantaneous permittivity and permeability.
 * Optional parameter handles check the mapping. Attach poles separately with Problem::add.
 * Keep the physical medium continuous across the layer entrance. Set the outer boundary
 * separately and resolve both the fastest pole and damping rate in the time step.
 * @code{.cpp}
 * const auto pml = physics::upml_tm(problem.equations(), {
 *     .electric=ez, .magnetic={hx,hy}, .lower={-1.,-1.}, .upper={1.,1.},
 *     .thickness=0.25, .sigma_max=100.});
 * problem.add(layer, pml);
 * problem.add(glass & layer, physics::couple(pole, pml));
 * @endcode
 */
template <std::size_t D, class E, class H>
struct UPML {
  E electric;                          ///< Electric components for the selected polarization.
  H magnetic;                          ///< Magnetic components for the selected polarization.
  std::optional<Parameter> epsilon{};  ///< Optional electric time parameter check.
  std::optional<Parameter> mu{};       ///< Optional magnetic time parameter check.
  std::array<double, D> lower{};       ///< Lower corner of the undamped box.
  std::array<double, D> upper{};       ///< Upper corner of the undamped box.
  double thickness{};                  ///< Positive ramp length along each axis.
  double sigma_max{};                  ///< Maximum damping rate in inverse time units.
  unsigned order = 3;                  ///< Positive polynomial degree.
};

/// Layer equations and the coefficients needed to add each pole on its overlap.
struct Layer : ADE {
  /// Layer coefficients for one field component.
  struct Component {
    Field target;         ///< Field damped by the layer.
    Coefficient damping;  ///< Local damping rate.
    /// Optional memory field and its coupling coefficient.
    std::optional<std::pair<Field, Coefficient>> memory{};
  };
  std::vector<Component> components;  ///< Per-field data for coupling dispersive poles.
};

/// Register once per independent pole on the intersection of pole and layer regions.
/// Use fresh factory calls for poles whose regions overlap so each has a unique handle.
[[nodiscard]] ADE couple(const Pole& pole, const Layer& layer);
/// Use a custom polarization or magnetic induction contribution directly.
[[nodiscard]] ADE couple(const Field& target, const Field& polarization, const Layer& layer);

/// Transverse E and H propagating along x. No PML memory is needed for nondispersive media.
[[nodiscard]] Layer upml_1d(const EquationSystem& system, const UPML<1, Field, Field>& layer);
/// TM polarization with Ez and (Hx, Hy).
[[nodiscard]] Layer upml_tm(const EquationSystem& system, const UPML<2, Field, FieldPair>& layer);
/// TE polarization with (Ex, Ey) and Hz.
[[nodiscard]] Layer upml_te(const EquationSystem& system, const UPML<2, FieldPair, Field>& layer);
/// Full Maxwell system with Cartesian components in x, y, z order.
[[nodiscard]] Layer upml_3d(const EquationSystem& system,
                            const UPML<3, FieldTriple, FieldTriple>& layer);
}  // namespace oiseau::dg::physics
