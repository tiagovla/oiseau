// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "oiseau/dg/physics/plane_wave.hpp"

namespace oiseau::dg::physics {
namespace {

TEST(test_plane_wave, one_dimensional_sign_impedance_and_delay) {
  const Field ey{"Ey"}, hz{"Hz"};
  const auto forward = plane_wave_1d({.electric = ey,
                                      .magnetic = hz,
                                      .direction = {1.0},
                                      .origin = {2.0},
                                      .epsilon = 4.0,
                                      .mu = 9.0,
                                      .waveform = [](double time) { return time; }});
  std::array<double, 1> point{2.25};
  std::array<double, 2> values{};
  forward.evaluate(2.5, point, values);
  EXPECT_NEAR(values[0], 1.0, 1e-14);
  EXPECT_NEAR(values[1], 2.0 / 3.0, 1e-14);
  EXPECT_EQ(forward.fields.size(), 2);
  EXPECT_EQ(forward.background, (std::vector<double>{4.0, 9.0}));

  const auto backward = plane_wave_1d({.electric = ey,
                                       .magnetic = hz,
                                       .direction = {-1.0},
                                       .origin = {2.0},
                                       .epsilon = 4.0,
                                       .mu = 9.0,
                                       .waveform = [](double time) { return time; }});
  point[0] = 1.75;
  backward.evaluate(2.5, point, values);
  EXPECT_NEAR(values[0], 1.0, 1e-14);
  EXPECT_NEAR(values[1], -2.0 / 3.0, 1e-14);
}

TEST(test_plane_wave, oblique_tm_uses_delay_and_magnetic_signs) {
  const Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  const auto incident = plane_wave_tm({.electric = ez,
                                       .magnetic = {hx, hy},
                                       .direction = {0.8, 0.6},
                                       .epsilon = 4.0,
                                       .mu = 9.0,
                                       .waveform = [](double time) { return time; }});
  std::array<double, 2> point{0.24, 0.18};
  std::array<double, 3> values{};
  incident.evaluate(2.3, point, values);
  EXPECT_NEAR(values[0], 0.5, 1e-14);
  EXPECT_NEAR(values[1], 0.2, 1e-14);
  EXPECT_NEAR(values[2], -4.0 / 15.0, 1e-14);
  EXPECT_EQ(incident.background, (std::vector<double>{4.0, 9.0, 9.0}));
}

TEST(test_plane_wave, oblique_te_and_three_dimensional_polarization) {
  const Field ex{"Ex"}, ey{"Ey"}, hz{"Hz"};
  const auto te = plane_wave_te({.electric = {ex, ey},
                                 .magnetic = hz,
                                 .direction = {0.6, 0.8},
                                 .epsilon = 4.0,
                                 .mu = 9.0,
                                 .waveform = [](double) { return 2.0; }});
  std::array<double, 2> point{};
  std::array<double, 3> values{};
  te.evaluate(1.0, point, values);
  EXPECT_NEAR(values[0], -2.4, 1e-14);
  EXPECT_NEAR(values[1], 1.8, 1e-14);
  EXPECT_NEAR(values[2], 2.0, 1e-14);

  const auto three_d = plane_wave_3d({.electric = {Field{"Ex"}, Field{"Ey"}, Field{"Ez"}},
                                      .magnetic = {Field{"Hx"}, Field{"Hy"}, Field{"Hz"}},
                                      .direction = {1.0, 0.0, 0.0},
                                      .polarization = {0.0, 1.0, 0.0},
                                      .epsilon = 4.0,
                                      .mu = 9.0,
                                      .waveform = [](double) { return 1.0; }});
  std::array<double, 3> point3{};
  std::array<double, 6> values3{};
  three_d.evaluate(0.0, point3, values3);
  EXPECT_EQ(values3, (std::array<double, 6>{0.0, 1.0, 0.0, 0.0, 0.0, 2.0 / 3.0}));
}

TEST(test_plane_wave, rejects_invalid_configuration_and_evaluation_dimensions) {
  const Field ey{"Ey"}, hz{"Hz"};
  EXPECT_THROW((void)plane_wave_1d({.electric = ey,
                                    .magnetic = hz,
                                    .direction = {0.0},
                                    .waveform = [](double) { return 1.; }}),
               std::invalid_argument);
  EXPECT_THROW((void)plane_wave_1d({.electric = ey, .magnetic = hz, .direction = {1.0}}),
               std::invalid_argument);
  EXPECT_THROW((void)plane_wave_1d({.electric = ey,
                                    .magnetic = hz,
                                    .direction = {1.0},
                                    .epsilon = 0.0,
                                    .waveform = [](double) { return 1.0; }}),
               std::invalid_argument);
  EXPECT_THROW((void)plane_wave_1d({.electric = ey,
                                    .magnetic = ey,
                                    .direction = {1.0},
                                    .waveform = [](double) { return 1.0; }}),
               std::invalid_argument);
  const auto incident = plane_wave_1d(
      {.electric = ey, .magnetic = hz, .direction = {1.0}, .waveform = [](double) { return 1.0; }});
  std::array<double, 2> wrong_point{};
  std::array<double, 2> values{};
  EXPECT_THROW(incident.evaluate(0.0, wrong_point, values), std::invalid_argument);

  EXPECT_THROW((void)plane_wave_3d({.electric = {Field{"Ex"}, Field{"Ey"}, Field{"Ez"}},
                                    .magnetic = {Field{"Hx"}, Field{"Hy"}, Field{"Hz"}},
                                    .direction = {1.0, 0.0, 0.0},
                                    .polarization = {1.0, 0.0, 0.0},
                                    .waveform = [](double) { return 1.0; }}),
               std::invalid_argument);
}

TEST(test_plane_wave, gaussian_pulses_are_centered_and_validated) {
  const auto pulse = gaussian({.center = 2.0, .width = 0.5});
  EXPECT_DOUBLE_EQ(pulse(2.0), 1.0);
  EXPECT_NEAR(pulse(2.5), std::exp(-0.5), 1e-14);

  const auto modulated = modulated_gaussian({.frequency = 1.0, .center = 2.0, .width = 0.5});
  EXPECT_DOUBLE_EQ(modulated(2.0), 1.0);
  EXPECT_NEAR(modulated(2.25), 0.0, 1e-14);
  EXPECT_NEAR(modulated(2.5), -std::exp(-0.5), 1e-14);

  EXPECT_THROW((void)gaussian({.center = 0.0, .width = 0.0}), std::invalid_argument);
  EXPECT_THROW((void)modulated_gaussian({.frequency = -1.0, .center = 0.0, .width = 1.0}),
               std::invalid_argument);
}
}  // namespace
}  // namespace oiseau::dg::physics
