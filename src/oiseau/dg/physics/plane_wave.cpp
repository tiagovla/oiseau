// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/physics/plane_wave.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace oiseau::dg::physics {
namespace {
constexpr double unit_tolerance = 1e-10;

template <std::size_t D>
double norm(const std::array<double, D>& value) {
  return std::accumulate(value.begin(), value.end(), 0.0, [](double result, double component) {
    return std::hypot(result, component);
  });
}

template <std::size_t D>
void validate_geometry(const std::array<double, D>& direction,
                       const std::array<double, D>& origin) {
  if (!std::ranges::all_of(direction, [](double x) { return std::isfinite(x); }) ||
      std::abs(norm(direction) - 1.0) > unit_tolerance) {
    throw std::invalid_argument("Plane-wave direction must be a finite unit vector");
  }
  if (!std::ranges::all_of(origin, [](double x) { return std::isfinite(x); })) {
    throw std::invalid_argument("Plane-wave origin must be finite");
  }
}

struct Medium {
  double speed;
  double impedance;
};

Medium validate_medium(double epsilon, double mu, const std::function<double(double)>& waveform) {
  if (!std::isfinite(epsilon) || epsilon <= 0.0 || !std::isfinite(mu) || mu <= 0.0) {
    throw std::invalid_argument("Plane-wave epsilon and mu must be finite and positive");
  }
  if (!waveform) throw std::invalid_argument("Plane-wave waveform cannot be empty");
  const double root_epsilon = std::sqrt(epsilon);
  const double root_mu = std::sqrt(mu);
  const Medium result{.speed = 1.0 / root_epsilon / root_mu, .impedance = root_mu / root_epsilon};
  if (!std::isfinite(result.speed) || result.speed <= 0.0 || !std::isfinite(result.impedance) ||
      result.impedance <= 0.0) {
    throw std::invalid_argument("Plane-wave material coefficients have unrepresentable wave speed");
  }
  return result;
}

void validate_fields(const std::vector<Field>& fields) {
  for (std::size_t i = 0; i < fields.size(); ++i) {
    if (std::ranges::any_of(std::span(fields).first(i),
                            [&](const Field& field) { return fields[i].same_as(field); })) {
      throw std::invalid_argument("Duplicate plane-wave field");
    }
  }
}

// All helpers list electric components before magnetic components.
IncidentField make_wave(const auto& wave, std::vector<Field> fields, std::size_t electric_count,
                        auto amplitudes) {
  validate_geometry(wave.direction, wave.origin);
  validate_fields(fields);
  const auto [speed, impedance] = validate_medium(wave.epsilon, wave.mu, wave.waveform);
  std::vector<double> background(fields.size(), wave.mu);
  std::fill_n(background.begin(), electric_count, wave.epsilon);
  return {.fields = std::move(fields),
          .evaluate =
              [direction = wave.direction, origin = wave.origin, speed, waveform = wave.waveform,
               scale = amplitudes(impedance)](double time, std::span<const double> point,
                                              std::span<double> values) {
                if (point.size() != direction.size() || values.size() != scale.size()) {
                  throw std::invalid_argument("Plane-wave evaluation dimension does not match");
                }
                double distance = 0.0;
                for (std::size_t i = 0; i < direction.size(); ++i) {
                  distance += direction[i] * (point[i] - origin[i]);
                }
                const double sample = waveform(time - distance / speed);
                std::ranges::transform(scale, values.begin(), [=](double a) { return a * sample; });
              },
          .dimension = wave.direction.size(),
          .background = std::move(background)};
}
}  // namespace

std::function<double(double)> gaussian(const GaussianParameters& pulse) {
  if (!std::isfinite(pulse.center) || !std::isfinite(pulse.width) || pulse.width <= 0.0) {
    throw std::invalid_argument(
        "Gaussian center must be finite and width must be finite and positive");
  }
  return [center = pulse.center, width = pulse.width](double time) {
    const double normalized = (time - center) / width;
    return std::exp(-0.5 * normalized * normalized);
  };
}

std::function<double(double)> modulated_gaussian(const ModulatedGaussianParameters& pulse) {
  if (!std::isfinite(pulse.frequency) || pulse.frequency < 0.0) {
    throw std::invalid_argument("Gaussian carrier frequency must be finite and nonnegative");
  }
  return [envelope = gaussian({.center = pulse.center, .width = pulse.width}),
          frequency = pulse.frequency, center = pulse.center](double time) {
    return envelope(time) * std::cos(2.0 * std::numbers::pi * frequency * (time - center));
  };
}

IncidentField plane_wave_1d(const PlaneWave1D& wave) {
  return make_wave(wave, {wave.electric, wave.magnetic}, 1,
                   [&](double z) { return std::array{1.0, wave.direction[0] / z}; });
}

IncidentField plane_wave_tm(const PlaneWaveTM& wave) {
  const auto& [hx, hy] = wave.magnetic;
  return make_wave(wave, {wave.electric, hx, hy}, 1, [&](double z) {
    return std::array{1.0, wave.direction[1] / z, -wave.direction[0] / z};
  });
}

IncidentField plane_wave_te(const PlaneWaveTE& wave) {
  const auto& [ex, ey] = wave.electric;
  return make_wave(wave, {ex, ey, wave.magnetic}, 2, [&](double z) {
    return std::array{-wave.direction[1] * z, wave.direction[0] * z, 1.0};
  });
}

IncidentField plane_wave_3d(const PlaneWave3D& wave) {
  const auto& d = wave.direction;
  const auto& p = wave.polarization;
  if (!std::ranges::all_of(p, [](double x) { return std::isfinite(x); }) ||
      std::abs(norm(p) - 1.0) > unit_tolerance ||
      std::abs(std::inner_product(d.begin(), d.end(), p.begin(), 0.0)) > unit_tolerance) {
    throw std::invalid_argument("Plane-wave polarization must be a transverse unit vector");
  }
  const auto& [ex, ey, ez] = wave.electric;
  const auto& [hx, hy, hz] = wave.magnetic;
  return make_wave(wave, {ex, ey, ez, hx, hy, hz}, 3, [&](double z) {
    return std::array{p[0],
                      p[1],
                      p[2],
                      (d[1] * p[2] - d[2] * p[1]) / z,
                      (d[2] * p[0] - d[0] * p[2]) / z,
                      (d[0] * p[1] - d[1] * p[0]) / z};
  });
}
}  // namespace oiseau::dg::physics
