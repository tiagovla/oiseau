// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

/**
 * @file
 * @brief Inject a right-going plane pulse into a closed total-field region.
 * @details First run an empty background to measure total-field/scattered-field
 * leakage, then place glass inside the total-field region and check its
 * normal-incidence Fresnel reflection in the scattered field.
 *
 * @verbatim
 * 0     0.25                1.0  1.25              1.75  2  x
 * |-------|------------------|----|------------------|----|
 * |  SF   |             total-field region           | SF |
 * | probe | incident -> |glass|                      |    |
 * @endverbatim
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <utility>
#include <vector>

#include "interface_flux.hpp"
#include "oiseau.hpp"

namespace {
using namespace oiseau::dg;
using namespace oiseau::mesh;
using Solver = solver::LinearDG1D;

constexpr std::size_t cells = 40;
constexpr std::size_t probe_cell = 4;  // x = 0.2, the left node of this cell.
constexpr double interface_x = 1.0;
constexpr double probe_x = 0.2;
constexpr double source_origin = -0.1;
constexpr double pulse_center = 0.25;
constexpr double sample_time =
    pulse_center + (interface_x - source_origin) + (interface_x - probe_x);

Mesh scattering_mesh() {
  std::vector<double> vertices(cells + 1);
  std::vector<std::vector<std::size_t>> connectivity(cells);
  std::vector<std::size_t> total, glass;
  total.reserve(30);
  glass.reserve(5);
  for (std::size_t i = 0; i < cells; ++i) {
    vertices[i] = 2.0 * static_cast<double>(i) / static_cast<double>(cells);
    connectivity[i] = {i, i + 1};
    if (i >= 5 && i < 35) total.push_back(i);   // [0.25, 1.75]
    if (i >= 20 && i < 25) glass.push_back(i);  // [1.00, 1.25]
  }
  vertices.back() = 2.0;
  const auto interval = get_cell_type(CellKind::Interval);
  Mesh mesh{Topology(std::move(connectivity), std::vector<CellType>(cells, interval)),
            oiseau::mesh::Geometry(std::move(vertices), 1)};
  mesh.add_region("total", std::move(total));
  mesh.add_region("glass", std::move(glass));
  mesh.add_region("absorber", {0, 1, 2, 37, 38, 39});
  return mesh;
}

struct Measurements {
  double incident_peak{};
  double scattered_peak{};
  double reflection{};
};

Measurements measure(const Space& space, bool add_glass) {
  const auto& mesh = space.mesh();
  const Field ey{"Ey"}, hz{"Hz"};
  const Parameter eps{"epsilon"}, mu{"mu"};
  const EquationSystem maxwell({ey, hz}, {eps * dt(ey) == -dx(hz), mu * dt(hz) == -dx(ey)});
  Problem problem(maxwell);
  problem.material({{eps, 1.0}, {mu, 1.0}});
  if (add_glass) problem.material(mesh.region("glass"), {{eps, 4.0}, {mu, 1.0}});
  problem.add(mesh.region("absorber"), physics::upml_1d(maxwell, {.electric = ey,
                                                                  .magnetic = hz,
                                                                  .lower = {0.15},
                                                                  .upper = {1.85},
                                                                  .thickness = 0.15,
                                                                  .sigma_max = 60.}));
  const auto incident = physics::plane_wave_1d({
      .electric = ey,
      .magnetic = hz,
      .direction = {1.0},
      .origin = {source_origin},
      .epsilon = 1.0,
      .mu = 1.0,
      .waveform =
          [](double t) {
            if (t <= 0.0 || t >= 2.0 * pulse_center) return 0.0;
            const double s = std::sin(std::numbers::pi * t / (2.0 * pulse_center));
            return s * s * s * s;
          },
  });
  problem.add(mesh.region("total"), TFSF{incident});

  const Solver simulation(space, problem, {.flux = wave_propagation::interface_flux(eps, mu)});
  auto state = simulation.zero_state();
  constexpr std::size_t steps = 860;
  constexpr double step_size = sample_time / steps;
  Measurements result;
  for (std::size_t i = 0; i < steps; ++i) {
    oiseau::time::LSRK54::step(simulation, state, i * step_size, step_size);
    const auto& u = state.groups.front();
    // Sample Ey at x=0.75 inside TF and x=0.2 outside it.
    result.incident_peak = std::max(result.incident_peak, std::abs(u(15, 0, 0)));
    result.reflection = u(probe_cell, 0, 0);
    result.scattered_peak = std::max(result.scattered_peak, std::abs(result.reflection));
  }
  return result;
}

}  // namespace

int main() {
  const auto mesh = scattering_mesh();
  const Space space(mesh, 3);
  const auto empty = measure(space, false);
  const auto glass = measure(space, true);
  constexpr double expected_reflection = -1.0 / 3.0;
  const double reflection_error = std::abs(glass.reflection - expected_reflection);
  std::cout << std::setprecision(10) << "Incident Ey peak           " << empty.incident_peak << '\n'
            << "Empty-background SF peak   " << empty.scattered_peak << '\n'
            << "Glass reflected Ey         " << glass.reflection << " (expected "
            << expected_reflection << ")\n"
            << "Fresnel amplitude error    " << reflection_error << '\n';

  // At sample_time the first reflection is at its peak; boundary and rear-face returns are later.
  return std::abs(empty.incident_peak - 1.) < 1e-3 && empty.scattered_peak < 1e-3 &&
                 reflection_error < 1e-3
             ? 0
             : 1;
}
