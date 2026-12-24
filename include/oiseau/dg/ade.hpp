// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <vector>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"

namespace oiseau::dg {

/** @brief Add a signed term to an evolution equation before dividing by its time coefficient. */
struct Coupling {
  Field target;                   ///< Active field whose equation receives the term.
  LinearExpression contribution;  ///< Linear combination of field values and local rates.
};

/**
 * @brief Linear auxiliary differential equations active only in an assigned region.
 * @details Each equation evolves one auxiliary field using primary and local field values.
 * Use dt(target) on the left for equations reading other rates on the right.
 * References to other models require a unique active field on every selected cell.
 * Couplings may also read auxiliary time derivatives, such as @c -dt(P), at the current
 * Runge-Kutta stage. Auxiliary fields start at zero and never enter face fluxes.
 * Set the instantaneous material with Problem::material. Choose the explicit time step
 * to resolve both wave propagation and the pole dynamics. A model with only couplings
 * adds a local source without allocating state. Couplings can target any active
 * equation, including a field in another model. Contributions add before scaling.
 *
 * @code{.cpp}
 * const Field p{"P"}, j{"J"};
 * problem.add(glass, ADE{
 *     .fields = {p, j},
 *     .equations = {dt(p) == j, dt(j) == 8.0 * e - j - 4.0 * p},
 *     .couplings = {{e, -j}},
 * });
 * @endcode
 * @see Problem::add
 */
struct ADE {
  std::vector<Field> fields;          ///< Local unknowns in storage order.
  std::vector<Equation> equations;    ///< One evolution equation per field, in any order.
  std::vector<Coupling> couplings{};  ///< Additive contributions to active equations.
};

}  // namespace oiseau::dg
