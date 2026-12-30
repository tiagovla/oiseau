// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <complex>

#include "oiseau/dg/ade.hpp"
#include "oiseau/dg/field.hpp"

/**
 * @brief Electric and magnetic dispersion models for a single field component.
 * @details Attach each electric pole once per dispersive electric component. For isotropic
 * media, use Ez in 2D TM, Ex and Ey in 2D TE, and Ex, Ey and Ez in 3D.
 * The conjugate-pair factory also accepts magnetic components. Each call creates
 * fresh auxiliary fields. For normalized units set epsilon0 = 1 in Lorentz, Debye
 * and Drude models. Conjugate pairs default to normalized units.
 * Phasors use @f$e^{j\omega t}@f$ with @f$j^2=-1@f$. Time differentiation
 * corresponds to @f$j\omega@f$, and Fourier analysis uses @f$e^{-j\omega t}@f$.
 *
 * @code{.cpp}
 * const physics::LorentzParameters pole{.omega0 = 2., .delta = 0.5,
 *                                    .delta_epsilon = 2., .epsilon0 = 1.};
 * for (const auto& field : {ex, ey, ez}) {
 *   problem.add(glass, physics::lorentz(field, pole));
 * }
 * @endcode
 */
namespace oiseau::dg::physics {

/// An ordinary ADE with the response handle needed to build an explicit layer correction.
struct Pole : ADE {
  Field target;    ///< Primary field coupled to the pole.
  Field response;  ///< Auxiliary field carrying the pole response.
  bool current{};  ///< Whether the response represents a current.
};

/// @brief Vacuum permittivity in F/m (CODATA 2022).
inline constexpr double VACUUM_PERMITTIVITY = 8.8541878188e-12;

/** @brief Parameters of a single electric Lorentz pole. */
struct LorentzParameters {
  double omega0{};                        ///< Resonant angular frequency in rad/s.
  double delta{};                         ///< Half the damping coefficient in inverse seconds.
  double delta_epsilon{};                 ///< Relative permittivity increment.
  double epsilon0 = VACUUM_PERMITTIVITY;  ///< Reference permittivity in F/m.
};

/** @brief Parameters of a single electric Debye pole. */
struct DebyeParameters {
  double delta_epsilon{};                 ///< Relative permittivity increment.
  double tau{};                           ///< Relaxation time in seconds.
  double epsilon0 = VACUUM_PERMITTIVITY;  ///< Reference permittivity in F/m.
};

/** @brief Parameters of a single electric Drude pole. */
struct DrudeParameters {
  double omega_p{};                       ///< Plasma angular frequency in rad/s.
  double gamma{};                         ///< Collision rate in inverse seconds.
  double epsilon0 = VACUUM_PERMITTIVITY;  ///< Reference permittivity in F/m.
};

/** @brief Parameters of one complex-conjugate dispersion pole pair. */
struct ConjugatePairParameters {
  std::complex<double> pole{};     ///< Complex pole a with nonpositive real part.
  std::complex<double> residue{};  ///< Complex residue c of the first pole.
  double scale = 1.;               ///< Use epsilon0 or mu0 for a relative fit in SI units.
};

/**
 * @brief Create a Lorentz pole with polarization P and current J.
 * @details @f$\dot P=J,\quad \dot J=\epsilon_0\Delta\epsilon\omega_0^2 E-2\delta J-\omega_0^2P@f$.
 * The pole contributes @f$-J@f$ to the electric equation.
 * @param electric Primary electric field component E.
 * @param parameters Pole coefficients with positive frequency and nonnegative damping.
 * @return An independent model for Problem::add.
 * @throws std::invalid_argument For invalid coefficients.
 */
[[nodiscard]] Pole lorentz(const Field& electric, const LorentzParameters& parameters);

/**
 * @brief Create a Debye pole contributing @f$-\dot P@f$ to the electric equation.
 * @details @f$\tau\dot P=\epsilon_0\Delta\epsilon E-P@f$.
 * @param electric Primary electric field component E.
 * @param parameters Pole coefficients with positive relaxation time.
 * @return An independent model for Problem::add.
 * @throws std::invalid_argument For invalid coefficients.
 */
[[nodiscard]] Pole debye(const Field& electric, const DebyeParameters& parameters);

/**
 * @brief Create a Drude pole contributing @f$-J@f$ to the electric equation.
 * @details @f$\dot J=\epsilon_0\omega_p^2 E-\gamma J@f$.
 * @param electric Primary electric field component E.
 * @param parameters Pole coefficients with positive frequency and nonnegative collision rate.
 * @return An independent model for Problem::add.
 * @throws std::invalid_argument For invalid coefficients.
 */
[[nodiscard]] Pole drude(const Field& electric, const DrudeParameters& parameters);

/**
 * @brief Create a complex-conjugate pole pair for an electric or magnetic field.
 * @details Supply one pole a and residue c. The response is
 * @f$\mathrm{scale}\,[c/(s-a)+\bar c/(s-\bar a)]@f$ with @f$s=j\omega@f$.
 * For a single real pole, pass half the desired real residue.
 * Two real fields store @f$P=2\Re(q)@f$ and @f$Q=2\Im(q)@f$ where
 * @f$\dot q=a q+\mathrm{scale}\,c F@f$. The field equation receives @f$-\dot P@f$.
 * @param field Electric or magnetic field component receiving the response.
 * @param parameters Finite pole and residue, nonpositive pole real part, and positive scale.
 * @return An independent model for Problem::add with response @c P.
 * @throws std::invalid_argument For invalid parameters or an overflowing scaled residue.
 */
[[nodiscard]] Pole conjugate_pair(const Field& field, const ConjugatePairParameters& parameters);

}  // namespace oiseau::dg::physics
