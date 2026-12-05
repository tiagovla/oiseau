// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <benchmark/registration.h>
#include <benchmark/state.h>
#include <benchmark/utils.h>

#include <cstddef>
#include <numbers>
#include <span>
#include <utility>
#include <vector>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/solver/linear_dg.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/geometry.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/time/rk4.hpp"
#include "oiseau/time/run.hpp"

namespace {
using namespace oiseau;

mesh::Mesh make_mesh(std::size_t divisions) {
  std::vector<double> coordinates;
  coordinates.reserve((divisions + 1) * (divisions + 1) * 2);
  for (std::size_t j = 0; j <= divisions; ++j) {
    for (std::size_t i = 0; i <= divisions; ++i) {
      coordinates.push_back(2.0 * static_cast<double>(i) / static_cast<double>(divisions));
      coordinates.push_back(static_cast<double>(j) / static_cast<double>(divisions));
    }
  }

  const auto vertex = [divisions](std::size_t i, std::size_t j) { return j * (divisions + 1) + i; };
  std::vector<std::vector<std::size_t>> connectivity;
  std::vector<mesh::CellType> cell_types;
  connectivity.reserve(divisions * divisions);
  cell_types.reserve(divisions * divisions);
  for (std::size_t j = 0; j < divisions; ++j) {
    for (std::size_t i = 0; i < divisions; ++i) {
      connectivity.push_back(
          {vertex(i, j), vertex(i + 1, j), vertex(i + 1, j + 1), vertex(i, j + 1)});
      cell_types.push_back(mesh::get_cell_type(mesh::CellKind::Quadrilateral));
    }
  }

  return {mesh::Topology(std::move(connectivity), std::move(cell_types)),
          mesh::Geometry(std::move(coordinates), 2)};
}

void pec_wall(std::span<const double>, const dg::solver::LinearDG2D::Normal&,
              std::span<double> exterior_trace) {
  exterior_trace[0] *= -1.0;
}

void tm_upwind_flux(std::span<const double> interior_trace, std::span<const double> exterior_trace,
                    const dg::solver::LinearDG2D::Normal& normal,
                    std::span<const double> interior_normal_flux,
                    std::span<const double> exterior_normal_flux, std::span<double> flux) {
  const auto [nx, ny] = normal;
  const double jump_ez = exterior_trace[0] - interior_trace[0];
  const double jump_ht =
      ny * (exterior_trace[1] - interior_trace[1]) - nx * (exterior_trace[2] - interior_trace[2]);
  flux[0] = 0.5 * (interior_normal_flux[0] + exterior_normal_flux[0] - jump_ez);
  flux[1] = 0.5 * (interior_normal_flux[1] + exterior_normal_flux[1] - ny * jump_ht);
  flux[2] = 0.5 * (interior_normal_flux[2] + exterior_normal_flux[2] + nx * jump_ht);
}

void BM_MaxwellCavity2D(benchmark::State& state) {
  constexpr unsigned order = 2;
  constexpr std::size_t steps_per_half_period = 256;
  constexpr std::size_t cycles = 3;
  constexpr std::size_t steps = cycles * 2 * steps_per_half_period;
  const double period = 4.0 / std::sqrt(5.0);
  const auto divisions = static_cast<std::size_t>(state.range(0));
  auto grid = make_mesh(divisions);
  const dg::Space space(grid, order);

  const dg::Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  const dg::EquationSystem equations(
      {ez, hx, hy},
      {dg::dt(ez) == dg::dx(hy) - dg::dy(hx), dg::dt(hx) == -dg::dy(ez), dg::dt(hy) == dg::dx(ez)});
  using Solver = dg::solver::LinearDG2D;
  const Solver solver(grid, space, equations,
                      Solver::Policies{.boundary_state = pec_wall, .flux_into = tm_upwind_flux});
  const auto initial = solver.initial_state(ez, [](double x, double y) {
    return std::sin(std::numbers::pi * x / 2.0) * std::sin(std::numbers::pi * y);
  });
  const auto time_step = period / static_cast<double>(2 * steps_per_half_period);
  time::RK4 rk4;

  for (auto _ : state) {
    state.PauseTiming();
    auto output = initial;
    state.ResumeTiming();
    time::run(rk4, solver, output, 0.0, time_step, steps);
    benchmark::DoNotOptimize(output.groups.front().data());
    benchmark::ClobberMemory();
  }
  state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(divisions * divisions) *
                          static_cast<std::int64_t>(steps));
}

BENCHMARK(BM_MaxwellCavity2D)->Arg(8)->Arg(32)->Unit(benchmark::kSecond);
}  // namespace
