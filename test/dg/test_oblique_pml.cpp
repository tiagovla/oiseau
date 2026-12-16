// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <utility>
#include <vector>

#include "oiseau.hpp"

namespace oiseau::dg {
namespace {
using Solver = solver::LinearDG2D;

mesh::Mesh rectangle(std::size_t nx, std::size_t ny) {
  constexpr double y_min = -2.;
  constexpr double y_max = 2.;
  std::vector<double> coordinates;
  coordinates.reserve((nx + 1) * (ny + 1) * 2);
  for (std::size_t j = 0; j <= ny; ++j) {
    const double y = y_min + (y_max - y_min) * static_cast<double>(j) / static_cast<double>(ny);
    for (std::size_t i = 0; i <= nx; ++i) {
      coordinates.push_back(static_cast<double>(i) / static_cast<double>(nx));
      coordinates.push_back(y);
    }
  }

  const auto vertex = [nx](std::size_t i, std::size_t j) { return j * (nx + 1) + i; };
  std::vector<std::vector<std::size_t>> cells;
  std::vector<mesh::CellType> types;
  cells.reserve(nx * ny);
  types.reserve(nx * ny);
  for (std::size_t j = 0; j < ny; ++j) {
    for (std::size_t i = 0; i < nx; ++i) {
      cells.push_back({vertex(i, j), vertex(i + 1, j), vertex(i + 1, j + 1), vertex(i, j + 1)});
      types.push_back(mesh::get_cell_type(mesh::CellKind::Quadrilateral));
    }
  }
  return {mesh::Topology(std::move(cells), std::move(types)),
          mesh::Geometry(std::move(coordinates), 2)};
}

void tm_upwind_flux(const Solver::FaceSample& face, std::span<double> flux) {
  enum Component : std::size_t { Ez, Hx, Hy };
  const auto [nx, ny] = face.normal();
  const double jump_ht = ny * face.jump(Hx) - nx * face.jump(Hy);
  flux[Ez] = face.average_flux(Ez) - 0.5 * face.jump(Ez);
  flux[Hx] = face.average_flux(Hx) - 0.5 * ny * jump_ht;
  flux[Hy] = face.average_flux(Hy) + 0.5 * nx * jump_ht;
}

void absorb_edges_and_reflect_right(std::span<const double> interior, const Solver::Normal& normal,
                                    std::span<double> exterior) {
  std::fill(exterior.begin(), exterior.end(), 0.);
  if (normal[0] > 0.5) {
    exterior[0] = -interior[0];
    std::copy(interior.begin() + 1, interior.end(), exterior.begin() + 1);
  }
}

double returned_peak(const Space& space, const solver::State& state) {
  double peak = 0.;
  for (std::size_t g = 0; g < space.element_groups().size(); ++g) {
    const auto& group = space.element_groups()[g];
    for (std::size_t cell = 0; cell < group.nodes.shape(0); ++cell) {
      for (std::size_t node = 0; node < group.nodes.shape(1); ++node) {
        const double x = group.nodes(cell, node, 0);
        const double y = group.nodes(cell, node, 1);
        // The first reflected front crosses this window before it can reach any other edge.
        if (x >= 0.35 && x < 0.5 && y >= 0. && y <= 0.5) {
          const auto value = std::abs(state.groups[g](cell, node, 0));
          if (!std::isfinite(value)) return value;
          peak = std::max(peak, value);
        }
      }
    }
  }
  return peak;
}

TEST(test_oblique_pml, tm_wave_reflection_is_attenuated_at_thirty_degrees) {
  constexpr std::size_t nx = 8;
  constexpr std::size_t ny = 16;
  constexpr double layer_start = 0.5;
  constexpr double layer_width = 0.5;
  constexpr double sigma_max = 15.;
  constexpr unsigned grading_order = 2;
  const double theta = std::numbers::pi / 6.;
  const double kx = std::cos(theta);
  const double ky = std::sin(theta);

  auto grid = rectangle(nx, ny);
  const Space space(grid, 2);
  const Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  const EquationSystem equations({ez, hx, hy},
                                 {dt(ez) == dx(hy) - dy(hx), dt(hx) == -dy(ez), dt(hy) == dx(ez)});
  Solver::Policies policies{.flux = tm_upwind_flux,
                            .boundary_state = absorb_edges_and_reflect_right};
  const Solver bare(space, equations, policies);

  std::vector<std::size_t> layer_cells;
  for (std::size_t j = 0; j < ny; ++j) {
    for (std::size_t i = static_cast<std::size_t>(layer_start * static_cast<double>(nx)); i < nx;
         ++i) {
      layer_cells.push_back(j * nx + i);
    }
  }
  const mesh::Region right_layer(1, "right UPML", std::move(layer_cells));
  Problem problem(equations);
  problem.add(right_layer, physics::upml_tm(problem.equations(), {.electric = ez,
                                                                  .magnetic = {hx, hy},
                                                                  .lower = {0., -2.},
                                                                  .upper = {layer_start, 2.},
                                                                  .thickness = layer_width,
                                                                  .sigma_max = sigma_max,
                                                                  .order = grading_order}));
  const Solver upml(space, problem, policies);

  const auto pulse = [=](double x, double y) {
    const double dx = x - 0.25;
    const double dy = y + 0.5;
    const double along_ray = kx * dx + ky * dy;
    const double across_ray = -ky * dx + kx * dy;
    return std::exp(-std::pow(along_ray / 0.14, 2) - std::pow(across_ray / 0.75, 2));
  };
  auto bare_state = bare.initial_state(ez, pulse);
  bare.set_initial_condition(bare_state, hx, [=](double x, double y) { return ky * pulse(x, y); });
  bare.set_initial_condition(bare_state, hy, [=](double x, double y) { return -kx * pulse(x, y); });
  auto upml_state = upml.initial_state(ez, pulse);
  upml.set_initial_condition(upml_state, hx, [=](double x, double y) { return ky * pulse(x, y); });
  upml.set_initial_condition(upml_state, hy, [=](double x, double y) { return -kx * pulse(x, y); });

  // From the beam center to the outer wall and back to x=0.45, at speed one.
  constexpr double probe_x = 0.45;
  const double final_time = ((1. - 0.25) + (1. - probe_x)) / kx;
  constexpr std::size_t steps = 100;
  time::RK4 rk4;
  time::run(rk4, bare, bare_state, 0., final_time / steps, steps);
  time::run(rk4, upml, upml_state, 0., final_time / steps, steps);

  const double bare_reflection = returned_peak(space, bare_state);
  const double upml_reflection = returned_peak(space, upml_state);
  ASSERT_TRUE(std::isfinite(bare_reflection));
  ASSERT_TRUE(std::isfinite(upml_reflection));
  ASSERT_GT(bare_reflection, 0.5);
  ASSERT_LT(bare_reflection, 1.2);

  // For sigma(x)=sigma_max*((x-layer_start)/layer_width)^2, the continuum PEC
  // round trip at angle theta is exp(-2*cos(theta)*integral(sigma dx)) ~= 0.013.
  // Require tenfold suppression despite the finite beam width and coarse grid.
  EXPECT_LT(upml_reflection / bare_reflection, 0.10)
      << "bare PEC return=" << bare_reflection << ", UPML return=" << upml_reflection;
}
}  // namespace
}  // namespace oiseau::dg
