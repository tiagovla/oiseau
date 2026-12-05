// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <benchmark/registration.h>
#include <benchmark/state.h>
#include <benchmark/utils.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <utility>
#include <vector>
#include <xtensor-blas/xlinalg.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"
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

mesh::Mesh make_square_cavity_mesh(std::size_t divisions) {
  std::vector<double> coordinates;
  coordinates.reserve((divisions + 1) * (divisions + 1) * 2);
  for (std::size_t j = 0; j <= divisions; ++j) {
    for (std::size_t i = 0; i <= divisions; ++i) {
      coordinates.push_back(static_cast<double>(i) / divisions);
      coordinates.push_back(static_cast<double>(j) / divisions);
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

struct CavitySimulation {
  using Solver = dg::solver::LinearDG2D;

  mesh::Mesh grid;
  dg::Space space;
  dg::Integration integration;
  dg::Field ez{"Ez"}, hx{"Hx"}, hy{"Hy"};
  dg::EquationSystem equations;
  Solver solver;
  dg::solver::State initial;

  CavitySimulation(unsigned order, std::size_t divisions)
      : grid(make_square_cavity_mesh(divisions)),
        space(grid, order),
        integration(grid, space),
        equations({ez, hx, hy}, {dg::dt(ez) == dg::dx(hy) - dg::dy(hx), dg::dt(hx) == -dg::dy(ez),
                                 dg::dt(hy) == dg::dx(ez)}),
        solver(grid, space, equations,
               Solver::Policies{.boundary_state = pec_wall, .flux_into = tm_upwind_flux}),
        initial(solver.initial_state(ez, [](double x, double y) {
          return std::sin(std::numbers::pi * x) * std::sin(std::numbers::pi * y);
        })) {}
};

double l2_em_error(const CavitySimulation& simulation, const dg::solver::State& sample,
                   double time) {
  const std::array field_indices = {simulation.equations.field_index(simulation.ez),
                                    simulation.equations.field_index(simulation.hx),
                                    simulation.equations.field_index(simulation.hy)};
  const auto omega = std::numbers::sqrt2 * std::numbers::pi;
  const auto phase = omega * time;
  const auto sin_phase = std::sin(phase);
  const auto cos_phase = std::cos(phase);
  const auto inv_sqrt2 = 1.0 / std::numbers::sqrt2;
  constexpr unsigned integration_order = 10;
  const auto integration_element =
      dg::nodal::get_ref_element(dg::nodal::RefElementType::Quadrilateral, integration_order);
  const auto& integration_nodes = integration_element->r();
  const auto integration_mass = integration_element->mass();
  double squared_error = 0.0;
  const auto groups = simulation.space.element_groups();
  for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
    const auto& group = groups[group_index];
    const auto& values = sample.groups[group_index];
    const auto source_element =
        dg::nodal::get_ref_element(dg::nodal::RefElementType::Quadrilateral, group.order);
    const auto interpolation =
        xt::linalg::dot(source_element->vandermonde(integration_nodes), source_element->inv_v());
    for (std::size_t cell = 0; cell < values.shape()[0]; ++cell) {
      const auto& cell_rule = simulation.integration.cell(group.cell_indices[cell]);
      std::vector<std::array<double, 3>> nodal_error(integration_nodes.shape()[0]);
      for (std::size_t node = 0; node < integration_nodes.shape()[0]; ++node) {
        double x = 0.0;
        double y = 0.0;
        std::array<double, 3> numerical{};
        for (std::size_t source_node = 0; source_node < values.shape()[1]; ++source_node) {
          const auto basis = interpolation(node, source_node);
          x += basis * group.nodes(cell, source_node, 0);
          y += basis * group.nodes(cell, source_node, 1);
          for (std::size_t field = 0; field < numerical.size(); ++field) {
            numerical[field] += basis * values(cell, source_node, field_indices[field]);
          }
        }
        const auto sin_x = std::sin(std::numbers::pi * x);
        const auto cos_x = std::cos(std::numbers::pi * x);
        const auto sin_y = std::sin(std::numbers::pi * y);
        const auto cos_y = std::cos(std::numbers::pi * y);
        const std::array exact = {sin_x * sin_y * cos_phase, -inv_sqrt2 * sin_x * cos_y * sin_phase,
                                  inv_sqrt2 * cos_x * sin_y * sin_phase};
        for (std::size_t field = 0; field < exact.size(); ++field) {
          nodal_error[node][field] = numerical[field] - exact[field];
        }
      }
      for (std::size_t field = 0; field < field_indices.size(); ++field) {
        for (std::size_t row = 0; row < nodal_error.size(); ++row) {
          for (std::size_t column = 0; column < nodal_error.size(); ++column) {
            squared_error += cell_rule.volume_jacobian * nodal_error[row][field] *
                             integration_mass(row, column) * nodal_error[column][field];
          }
        }
      }
    }
  }
  return std::sqrt(squared_error);
}

void BM_MaxwellCavityPConvergence(benchmark::State& state) {
  constexpr std::size_t divisions = 8;
  constexpr unsigned max_order = 8;
  constexpr std::size_t steps = 256 * (max_order + 1) * (max_order + 1) / 9;
  const auto order = static_cast<unsigned>(state.range(0));
  CavitySimulation simulation(order, divisions);
  constexpr double half_period = std::numbers::sqrt2 / 2.0;
  const auto time_step = half_period / static_cast<double>(steps);
  time::RK4 rk4;

  for (auto _ : state) {
    state.PauseTiming();
    auto final_state = simulation.initial;
    state.ResumeTiming();
    time::run(rk4, simulation.solver, final_state, 0.0, time_step, steps);
    state.PauseTiming();
    state.counters["L2_EM"] = l2_em_error(simulation, final_state, half_period);
    state.counters["dt"] = time_step;
    state.counters["steps"] = static_cast<double>(steps);
    benchmark::DoNotOptimize(final_state.groups.front().data());
    state.ResumeTiming();
  }
}

void BM_MaxwellCavityHConvergence(benchmark::State& state) {
  constexpr unsigned order = 4;
  constexpr std::size_t divisions_max = 16;
  constexpr std::size_t steps_per_8_cells = (256 * (order + 1) * (order + 1) + 8) / 9;
  constexpr std::size_t steps = 4 * steps_per_8_cells * divisions_max / 8;
  const auto divisions = static_cast<std::size_t>(state.range(0));
  CavitySimulation simulation(order, divisions);
  constexpr double half_period = std::numbers::sqrt2 / 2.0;
  const auto time_step = half_period / static_cast<double>(steps);
  time::RK4 rk4;

  for (auto _ : state) {
    state.PauseTiming();
    auto final_state = simulation.initial;
    state.ResumeTiming();
    time::run(rk4, simulation.solver, final_state, 0.0, time_step, steps);
    state.PauseTiming();
    state.counters["L2_EM"] = l2_em_error(simulation, final_state, half_period);
    state.counters["h"] = 1.0 / static_cast<double>(divisions);
    state.counters["dt"] = time_step;
    state.counters["steps"] = static_cast<double>(steps);
    benchmark::DoNotOptimize(final_state.groups.front().data());
    state.ResumeTiming();
  }
}

void BM_MaxwellCavityTemporalConvergence(benchmark::State& state) {
  constexpr unsigned order = 8;
  constexpr std::size_t divisions = 8;
  const auto steps = static_cast<std::size_t>(state.range(0));
  CavitySimulation simulation(order, divisions);
  constexpr double half_period = std::numbers::sqrt2 / 2.0;
  const auto time_step = half_period / static_cast<double>(steps);
  time::RK4 rk4;

  for (auto _ : state) {
    state.PauseTiming();
    auto final_state = simulation.initial;
    state.ResumeTiming();
    time::run(rk4, simulation.solver, final_state, 0.0, time_step, steps);
    state.PauseTiming();
    state.counters["L2_EM"] = l2_em_error(simulation, final_state, half_period);
    state.counters["dt"] = time_step;
    state.counters["steps"] = static_cast<double>(steps);
    benchmark::DoNotOptimize(final_state.groups.front().data());
    state.ResumeTiming();
  }
}

BENCHMARK(BM_MaxwellCavityPConvergence)->DenseRange(1, 8)->Iterations(1)->Unit(benchmark::kSecond);
BENCHMARK(BM_MaxwellCavityHConvergence)
    ->Arg(4)
    ->Arg(8)
    ->Arg(16)
    ->Iterations(1)
    ->Unit(benchmark::kSecond);
BENCHMARK(BM_MaxwellCavityTemporalConvergence)
    ->Arg(576)
    ->Arg(1152)
    ->Arg(2304)
    ->Arg(4608)
    ->Iterations(1)
    ->Unit(benchmark::kSecond);
}  // namespace
