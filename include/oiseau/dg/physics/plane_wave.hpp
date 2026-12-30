// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <functional>

#include "oiseau/dg/field.hpp"
#include "oiseau/dg/tfsf.hpp"

namespace oiseau::dg::physics {

/// Scalar electric and magnetic field components for a plane wave.
template <std::size_t D, class E, class H>
struct PlaneWave {
  E electric;                              ///< Electric field components.
  H magnetic;                              ///< Magnetic field components.
  std::array<double, D> direction{};       ///< Unit propagation direction.
  std::array<double, D> origin{};          ///< Position where waveform time is zero.
  double epsilon = 1.0;                    ///< Background permittivity.
  double mu = 1.0;                         ///< Background permeability.
  std::function<double(double)> waveform;  ///< Pulse amplitude as a function of delayed time.
};

/// One-dimensional wave with scalar electric and magnetic fields.
using PlaneWave1D = PlaneWave<1, Field, Field>;
/// Transverse magnetic wave with an out-of-plane electric field.
using PlaneWaveTM = PlaneWave<2, Field, std::array<Field, 2>>;
/// Transverse electric wave with an out-of-plane magnetic field.
using PlaneWaveTE = PlaneWave<2, std::array<Field, 2>, Field>;

/// Full 3D Maxwell plane wave with a unit transverse electric polarization.
struct PlaneWave3D {
  std::array<Field, 3> electric;      ///< Cartesian electric fields.
  std::array<Field, 3> magnetic;      ///< Cartesian magnetic fields.
  std::array<double, 3> direction{};  ///< Unit propagation direction.
  std::array<double, 3> origin{};     ///< Position of zero propagation delay.
  /// Unit electric polarization perpendicular to propagation.
  std::array<double, 3> polarization{};
  double epsilon = 1.0;  ///< Background permittivity.
  double mu = 1.0;       ///< Background permeability.
  /// Amplitude as a function of delayed time.
  std::function<double(double)> waveform;
};

/// Gaussian pulse with `width` as its standard deviation in time units.
struct GaussianParameters {
  double center{};  ///< Time of peak amplitude.
  double width{};   ///< Standard deviation in time units.
};

/// Cosine-modulated Gaussian with zero carrier phase at `center`.
struct ModulatedGaussianParameters {
  double frequency{};  ///< Carrier frequency in cycles per time unit.
  double center{};     ///< Time of peak envelope amplitude.
  double width{};      ///< Envelope standard deviation in time units.
};

/// Return exp(-0.5 * ((t - center) / width)^2).
[[nodiscard]] std::function<double(double)> gaussian(const GaussianParameters& pulse);
/// Return a Gaussian envelope times cos(2*pi*frequency*(t-center)).
[[nodiscard]] std::function<double(double)> modulated_gaussian(
    const ModulatedGaussianParameters& pulse);

/// Create a 1D wave with fields (Ey, Hz), where +x propagation has positive Hz.
[[nodiscard]] IncidentField plane_wave_1d(const PlaneWave1D& wave);
/// Create a 2D TM wave with fields (Ez, Hx, Hy).
[[nodiscard]] IncidentField plane_wave_tm(const PlaneWaveTM& wave);
/// Create a 2D TE wave with fields (Ex, Ey, Hz).
[[nodiscard]] IncidentField plane_wave_te(const PlaneWaveTE& wave);
/// Create a 3D wave with fields (Ex, Ey, Ez, Hx, Hy, Hz).
[[nodiscard]] IncidentField plane_wave_3d(const PlaneWave3D& wave);

}  // namespace oiseau::dg::physics
