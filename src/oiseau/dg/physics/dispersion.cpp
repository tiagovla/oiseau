// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/physics/dispersion.hpp"

#include <cmath>
#include <stdexcept>

namespace oiseau::dg::physics {

namespace {
void check_pole(double epsilon0, double frequency, double damping) {
  if (!std::isfinite(epsilon0) || epsilon0 <= 0. || !std::isfinite(frequency) || frequency <= 0. ||
      !std::isfinite(damping) || damping < 0.) {
    throw std::invalid_argument(
        "Expected positive permittivity and frequency and nonnegative damping");
  }
}
}  // namespace

Pole lorentz(const Field& electric, const LorentzParameters& p) {
  check_pole(p.epsilon0, p.omega0, p.delta);
  const Field polarization{"P"}, current{"J"};
  const double squared = p.omega0 * p.omega0;
  return {ADE{.fields = {polarization, current},
              .equations = {dt(polarization) == current,
                            dt(current) == p.epsilon0 * p.delta_epsilon * squared * electric -
                                               2. * p.delta * current - squared * polarization},
              .couplings = {{.target = electric, .contribution = -current}}},
          electric, polarization};
}

Pole debye(const Field& electric, const DebyeParameters& p) {
  if (!std::isfinite(p.tau) || p.tau <= 0. || !std::isfinite(p.epsilon0) || p.epsilon0 <= 0.) {
    throw std::invalid_argument(
        "Debye permittivity and relaxation time must be finite and positive");
  }
  const Field polarization{"P"};
  return {ADE{.fields = {polarization},
              .equations = {dt(polarization) ==
                            (p.epsilon0 * p.delta_epsilon * electric - polarization) / p.tau},
              .couplings = {{.target = electric, .contribution = -dt(polarization)}}},
          electric, polarization};
}

Pole drude(const Field& electric, const DrudeParameters& p) {
  check_pole(p.epsilon0, p.omega_p, p.gamma);
  const Field current{"J"};
  return {ADE{.fields = {current},
              .equations = {dt(current) ==
                            p.epsilon0 * p.omega_p * p.omega_p * electric - p.gamma * current},
              .couplings = {{.target = electric, .contribution = -current}}},
          electric, current, true};
}

Pole conjugate_pair(const Field& field, const ConjugatePairParameters& p) {
  if (!std::isfinite(p.pole.real()) || !std::isfinite(p.pole.imag()) || p.pole.real() > 0. ||
      !std::isfinite(p.residue.real()) || !std::isfinite(p.residue.imag()) ||
      !std::isfinite(p.scale) || p.scale <= 0.) {
    throw std::invalid_argument(
        "Conjugate-pair coefficients must be finite, with nonpositive pole real part and positive "
        "scale");
  }
  const double drive_real = 2. * (p.scale * p.residue.real());
  const double drive_imag = 2. * (p.scale * p.residue.imag());
  if (!std::isfinite(drive_real) || !std::isfinite(drive_imag)) {
    throw std::invalid_argument("Scaled conjugate-pair residue must be finite");
  }

  const Field polarization{"P"}, quadrature{"Q"};
  return {ADE{.fields = {polarization, quadrature},
              .equations = {dt(polarization) == p.pole.real() * polarization -
                                                    p.pole.imag() * quadrature + drive_real * field,
                            dt(quadrature) == p.pole.imag() * polarization +
                                                  p.pole.real() * quadrature + drive_imag * field},
              .couplings = {{.target = field, .contribution = -dt(polarization)}}},
          field, polarization};
}

}  // namespace oiseau::dg::physics
