// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau.hpp"

namespace oiseau::dg {
namespace {
using Solver = solver::LinearDG1D;
using Complex = std::complex<double>;
constexpr Complex j{0., 1.};

mesh::Mesh line(std::size_t cells, double lower, double upper) {
  const auto interval = mesh::get_cell_type(mesh::CellKind::Interval);
  std::vector<std::vector<std::size_t>> connectivity;
  std::vector<mesh::CellType> types(cells, interval);
  std::vector<double> coordinates(cells + 1);
  connectivity.reserve(cells);
  for (std::size_t i = 0; i <= cells; ++i) {
    coordinates[i] = lower + (upper - lower) * static_cast<double>(i) / static_cast<double>(cells);
    if (i < cells) connectivity.push_back({i, i + 1});
  }
  return {mesh::Topology(std::move(connectivity), std::move(types)),
          mesh::Geometry(std::move(coordinates), 1)};
}

std::vector<std::size_t> indices(std::size_t begin, std::size_t end) {
  std::vector<std::size_t> result(end - begin);
  for (std::size_t i = 0; i < result.size(); ++i) result[i] = begin + i;
  return result;
}

struct Probe {
  std::size_t group{};
  std::size_t row{};
  std::size_t node{};
};

Probe find_probe(const Space& space, double x) {
  for (std::size_t group = 0; group < space.element_groups().size(); ++group) {
    const auto& nodes = space.element_groups()[group].nodes;
    for (std::size_t row = 0; row < nodes.shape()[0]; ++row) {
      for (std::size_t node = 0; node < nodes.shape()[1]; ++node) {
        if (std::abs(nodes(row, node, 0) - x) < 1e-11) return {group, row, node};
      }
    }
  }
  throw std::invalid_argument("Probe coordinate is not a DG node");
}

void check_harmonic_response(const Field& electric, ADE model, double omega,
                             const std::vector<Complex>& phasors, const std::string& name) {
  SCOPED_TRACE(name);
  ASSERT_EQ(model.fields.size(), phasors.size());
  // Impose E = cos(omega t) independently of the response of the pole.
  model.couplings.clear();
  auto grid = line(1, 0., 1.);
  grid.add_region("material", {0});
  const Space space(grid, 1);
  const Field sine{"sin"};
  Problem problem(EquationSystem({electric, sine},
                                 {dt(electric) == -omega * sine, dt(sine) == omega * electric}));
  problem.add(grid.region("material"), model);
  Solver simulation(space, problem, {.flux = Solver::rusanov([](const auto&) { return 0.; })});
  auto state = simulation.initial_state(electric, [](double) { return 1.; });
  for (std::size_t i = 0; i < phasors.size(); ++i) {
    simulation.set_initial_condition(state, model.fields[i],
                                     [&](double) { return phasors[i].real(); });
  }

  // With exp(j omega t), the two samples recover the real and negative imaginary parts.
  constexpr std::size_t steps_per_cycle = 128;
  const double step = 2. * std::numbers::pi / (omega * steps_per_cycle);
  time::RK4 integrator;
  const auto elapsed = time::run(integrator, simulation, state, 0., step, 2 * steps_per_cycle);
  const auto in_phase = state.auxiliary.front();
  time::run(integrator, simulation, state, elapsed, step, steps_per_cycle / 4);
  for (std::size_t i = 0; i < phasors.size(); ++i) {
    const Complex measured{in_phase(0, 0, i), -state.auxiliary.front()(0, 0, i)};
    EXPECT_LT(std::abs(measured - phasors[i]), 3.e-6 * std::max(1., std::abs(phasors[i])));
  }
}

TEST(test_dispersion, factories_reproduce_frequency_domain_susceptibility) {
  const Field electric{"E"};
  constexpr double omega = 2.4;

  constexpr double lorentz_frequency = 5.;
  constexpr double lorentz_damping = 0.3;
  constexpr double lorentz_strength = 1.7;
  const Complex lorentz_chi =
      lorentz_strength * lorentz_frequency * lorentz_frequency /
      (lorentz_frequency * lorentz_frequency - omega * omega + j * 2. * lorentz_damping * omega);
  check_harmonic_response(electric,
                          physics::lorentz(electric, {.omega0 = lorentz_frequency,
                                                      .delta = lorentz_damping,
                                                      .delta_epsilon = lorentz_strength,
                                                      .epsilon0 = 1.}),
                          omega, {lorentz_chi, j * omega * lorentz_chi}, "Lorentz");

  constexpr double debye_strength = 1.3;
  constexpr double debye_time = 0.4;
  const Complex debye_chi = debye_strength / (1. + j * omega * debye_time);
  check_harmonic_response(
      electric,
      physics::debye(electric,
                     {.delta_epsilon = debye_strength, .tau = debye_time, .epsilon0 = 1.}),
      omega, {debye_chi}, "Debye");

  constexpr double plasma_frequency = 2.7;
  constexpr double collision_rate = 0.8;
  const Complex drude_chi =
      plasma_frequency * plasma_frequency / (-omega * omega + j * collision_rate * omega);
  check_harmonic_response(
      electric,
      physics::drude(electric,
                     {.omega_p = plasma_frequency, .gamma = collision_rate, .epsilon0 = 1.}),
      omega, {j * omega * drude_chi}, "Drude");
}

TEST(test_dispersion, conjugate_pair_reproduces_complex_susceptibility) {
  const Field electric{"E"};
  constexpr double omega = 1.9;
  const physics::ConjugatePairParameters parameters{
      .pole = {-0.7, 1.1}, .residue = {0.8, -0.45}, .scale = 1.6};
  const auto pole = physics::conjugate_pair(electric, parameters);
  ASSERT_EQ(pole.fields.size(), 2u);
  EXPECT_TRUE(pole.target.same_as(electric));
  EXPECT_TRUE(pole.response.same_as(pole.fields[0]));

  const Complex positive_frequency =
      parameters.scale * parameters.residue / (j * omega - parameters.pole);
  const Complex conjugate_frequency =
      parameters.scale * std::conj(parameters.residue) / (j * omega - std::conj(parameters.pole));
  check_harmonic_response(
      electric, pole, omega,
      {positive_frequency + conjugate_frequency, -j * (positive_frequency - conjugate_frequency)},
      "conjugate pair");
}

TEST(test_dispersion, conjugate_pairs_sum_before_scaling_electric_and_magnetic_rates) {
  auto grid = line(1, 0., 1.);
  grid.add_region("material", {0});
  const auto& material = grid.region("material");
  const Field e{"E"}, h{"H"};
  const Parameter eps{"epsilon"}, mu{"mu"};
  Problem problem(EquationSystem({e, h}, {eps * dt(e) == -dx(h), mu * dt(h) == -dx(e)}));
  problem.material({{eps, 2.}, {mu, 4.}});
  problem.add(material, physics::conjugate_pair(e, {.pole = {-1., 2.}, .residue = {1., -1.}}));
  problem.add(material, physics::conjugate_pair(e, {.pole = {0., -2.}, .residue = {2., 1.}}));
  problem.add(material,
              physics::conjugate_pair(h, {.pole = {-1., 0.}, .residue = {3., 0.}, .scale = 0.5}));

  const Space space(grid, 1);
  Solver simulation(space, problem, {.flux = Solver::rusanov([](auto) { return 1.; })});
  auto state = simulation.zero_state();
  state.groups[0].fill(1.);
  state.auxiliary[0].fill(1.);
  const auto rhs = simulation.rhs(state);
  // Constant E = H = 1. Only the first pair starts with nonzero P = Q = 1.
  EXPECT_NEAR(rhs.groups[0](0, 0, 0), -((-1. - 2. + 2.) + 4.) / 2., 1e-12);
  EXPECT_NEAR(rhs.groups[0](0, 0, 1), -3. / 4., 1e-12);
}

TEST(test_dispersion, conjugate_pair_rejects_invalid_coefficients) {
  const Field field{"E"};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const physics::ConjugatePairParameters invalid[]{
      {.pole = {nan, 0.}},
      {.pole = {-1., inf}},
      {.pole = {0.1, 0.}},
      {.residue = {nan, 0.}},
      {.residue = {1., inf}},
      {.scale = nan},
      {.scale = 0.},
      {.scale = -1.},
      {.residue = {0., std::numeric_limits<double>::max()}}};
  for (const auto& parameters : invalid) {
    EXPECT_THROW((void)physics::conjugate_pair(field, parameters), std::invalid_argument);
  }
}

TEST(test_dispersion, lorentz_pulse_reflection_matches_dispersive_fresnel_coefficient) {
  constexpr std::size_t cell_count = 60;
  constexpr std::size_t interface_cell = 50;
  constexpr double lower = -2.5;
  constexpr double upper = 1.;
  constexpr double cell_width = (upper - lower) / static_cast<double>(cell_count);
  constexpr double interface_x = lower + static_cast<double>(interface_cell) * cell_width;
  constexpr double probe_x = lower + (34.5 * (upper - lower) / cell_count);
  constexpr double source_x = probe_x - 0.875;
  constexpr double sigma = 0.24;
  constexpr double omega = 12.;
  constexpr double omega0 = 20.;
  constexpr double damping = 0.25;
  constexpr double strength = 1.5;

  auto grid = line(cell_count, lower, upper);
  grid.add_region("dispersive", indices(interface_cell, cell_count));
  const Space space(grid, 2);
  const Field electric{"E"}, magnetic{"H"};
  Problem problem(EquationSystem({electric, magnetic},
                                 {dt(electric) == -dx(magnetic), dt(magnetic) == -dx(electric)}));
  problem.boundary_state(
      [](std::span<const double>, std::span<const double>, std::span<double> exterior) {
        std::fill(exterior.begin(), exterior.end(), 0.);
      });
  problem.add(grid.region("dispersive"),
              physics::lorentz(
                  electric,
                  {.omega0 = omega0, .delta = damping, .delta_epsilon = strength, .epsilon0 = 1.}));
  Solver simulation(space, problem, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  const auto pulse = [](double x) {
    const double envelope = (x - source_x) / sigma;
    return std::exp(-0.5 * envelope * envelope) * std::cos(omega * (x - source_x));
  };
  auto state = simulation.initial_state(electric, pulse);
  simulation.set_initial_condition(state, magnetic, pulse);

  const auto probe = find_probe(space, probe_x);
  constexpr double time_step = 0.007;
  constexpr std::size_t step_count = 500;
  constexpr double incident_center = probe_x - source_x;
  constexpr double reflected_center = (interface_x - source_x) + (interface_x - probe_x);
  std::vector<double> trace(step_count + 1);
  const auto sample = [&] { return state.groups[probe.group](probe.row, probe.node, 0); };
  trace[0] = sample();
  time::RK4 integrator;
  for (std::size_t step = 0; step < step_count; ++step) {
    const double time = static_cast<double>(step) * time_step;
    integrator.step(simulation, state, time, time_step);
    trace[step + 1] = sample();
  }

  const auto fourier_component = [&](double center) {
    Complex result{};
    const double start = center - 3. * sigma;
    const double finish = center + 3. * sigma;
    for (std::size_t i = 0; i <= step_count; ++i) {
      const double time = static_cast<double>(i) * time_step;
      if (time < start || time > finish) continue;
      const double endpoint_weight = (i == 0 || i == step_count) ? 0.5 : 1.;
      result += endpoint_weight * trace[i] * std::exp(-j * omega * time);
    }
    return result * time_step;
  };
  const Complex incident = fourier_component(incident_center);
  const Complex reflected = fourier_component(reflected_center);
  ASSERT_GT(std::abs(incident), 1e-3);
  // Undo the round-trip phase delay between the probe and interface at unit wave speed.
  const Complex measured =
      reflected / incident * std::exp(j * 2. * omega * (interface_x - probe_x));

  // With exp(j omega t), this passive pole has negative imaginary susceptibility.
  // E reflection at normal incidence is (n_1 - n_2)/(n_1 + n_2).
  const Complex susceptibility =
      strength * omega0 * omega0 / (omega0 * omega0 - omega * omega + j * 2. * damping * omega);
  const Complex refractive_index = std::sqrt(Complex(1., 0.) + susceptibility);
  const Complex fresnel =
      (Complex(1., 0.) - refractive_index) / (Complex(1., 0.) + refractive_index);
  // Allow one percentage point for discretization and the finite pulse windows.
  EXPECT_LT(std::abs(measured - fresnel), 0.01);
}

TEST(test_dispersion, damped_lorentz_field_and_pole_energy_decays_over_long_time) {
  constexpr double epsilon0 = 1.;
  constexpr double omega0 = 2.;
  constexpr double damping = 0.5;
  constexpr double strength = 2.;
  auto grid = line(1, 0., 1.);
  grid.add_region("dispersive", {0});
  const Space space(grid, 1);
  const Field electric{"E"}, magnetic{"H"};
  Problem problem(EquationSystem({electric, magnetic},
                                 {dt(electric) == -dx(magnetic), dt(magnetic) == -dx(electric)}));
  const auto pole = physics::lorentz(
      electric,
      {.omega0 = omega0, .delta = damping, .delta_epsilon = strength, .epsilon0 = epsilon0});
  problem.add(grid.region("dispersive"), pole);
  Solver simulation(space, problem, {.flux = Solver::rusanov([](const auto&) { return 1.; })});
  auto state = simulation.initial_state(pole.fields[1], [](double) { return 1.; });

  const auto energy = [&] {
    const double e = state.groups[0](0, 0, 0);
    const double h = state.groups[0](0, 0, 1);
    const double p = state.auxiliary[0](0, 0, 0);
    const double current = state.auxiliary[0](0, 0, 1);
    return 0.5 * (e * e + h * h) +
           (p * p + current * current / (omega0 * omega0)) / (2. * epsilon0 * strength);
  };
  constexpr double time_step = 1. / 256.;
  constexpr std::size_t step_count = 30 * 256;
  const double initial_energy = energy();
  double previous_energy = initial_energy;
  time::RK4 integrator;
  for (std::size_t step = 0; step < step_count; ++step) {
    integrator.step(simulation, state, static_cast<double>(step) * time_step, time_step);
    const double current_energy = energy();
    EXPECT_LE(current_energy, previous_energy + 1e-12 * initial_energy);
    previous_energy = current_energy;
  }
  EXPECT_LT(energy(), 1e-6 * initial_energy);
}
}  // namespace
}  // namespace oiseau::dg
