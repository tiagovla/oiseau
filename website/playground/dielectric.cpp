// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <emscripten/bind.h>
#include <emscripten/val.h>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>
#include <xtensor/views/xview.hpp>

#include "oiseau.hpp"

namespace {
using emscripten::val;
using namespace oiseau::dg;

oiseau::mesh::Mesh interface_mesh(std::size_t cells_per_medium) {
  using namespace oiseau::mesh;
  const auto count = 2 * cells_per_medium;
  std::vector<double> vertices(count + 1);
  std::vector<std::vector<std::size_t>> cells(count);
  std::vector<std::size_t> glass;
  for (std::size_t i = 0; i < count; ++i) {
    vertices[i] = static_cast<double>(i) / cells_per_medium;
    cells[i] = {i, i + 1};
    if (i >= cells_per_medium) glass.push_back(i);
  }
  vertices.back() = 2.0;
  const auto interval = get_cell_type(CellKind::Interval);
  Mesh mesh{Topology(std::move(cells), std::vector<CellType>(count, interval)),
            oiseau::mesh::Geometry(std::move(vertices), 1)};
  mesh.add_region("glass", std::move(glass));
  return mesh;
}

val field_values(const solver::State& state, std::size_t component) {
  const auto values = xt::view(state.groups.front(), xt::all(), xt::all(), component);
  return val::array(values.begin(), values.end());
}

val simulate(double epsilon_real, double epsilon_imag) {
  if (!(epsilon_real >= 1 && epsilon_real <= 9 && epsilon_imag >= 0 && epsilon_imag <= 2)) {
    throw std::invalid_argument("Glass permittivity outside the playground range");
  }

  const auto mesh = interface_mesh(32);
  const Space space(mesh, 3);
  const Field ey{"Ey"}, hz{"Hz"};
  const Parameter epsilon{"epsilon"};
  const EquationSystem maxwell({ey, hz}, {epsilon * dt(ey) == -dx(hz), dt(hz) == -dx(ey)});

  Problem problem(maxwell);
  const auto& glass = mesh.region("glass");
  problem.material({{epsilon, 1.0}});
  problem.material(glass, {{epsilon, epsilon_real}});

  // Match the imaginary permittivity at the inverse pulse width, ω = 10.
  const double conductivity = 10.0 * epsilon_imag;
  if (conductivity > 0) {
    problem.add(glass, ADE{.fields = {},
                           .equations = {},
                           .couplings = {{.target = ey, .contribution = -conductivity * ey}}});
  }

  using Solver = solver::LinearDG1D;
  const Solver simulation(space, problem,
                          {.flux = Solver::rusanov([](const auto&) { return 1.0; })});
  const auto pulse = [](double x) { return std::exp(-100.0 * (x - 0.5) * (x - 0.5)); };
  auto state = simulation.initial_state(ey, pulse);
  simulation.set_initial_condition(state, hz, pulse);

  constexpr int intervals = 32;
  constexpr int steps_per_frame = 16;
  constexpr double dt = 1.0 / (intervals * steps_per_frame);
  oiseau::time::RK4 integrator;
  double time = 0.0;
  auto times = val::array();
  auto electric = val::array();
  auto magnetic = val::array();
  for (int frame = 0; frame <= intervals; ++frame) {
    if (frame > 0) {
      time = oiseau::time::run(integrator, simulation, state, time, dt, steps_per_frame);
    }
    times.set(frame, time);
    electric.set(frame, field_values(state, maxwell.field_index(ey)));
    magnetic.set(frame, field_values(state, maxwell.field_index(hz)));
  }

  auto fields = val::object();
  fields.set("Ey", electric);
  fields.set("Hz", magnetic);
  const auto& nodes = space.element_groups().front().nodes;
  auto result = val::object();
  result.set("x", val::array(nodes.begin(), nodes.end()));
  result.set("times", times);
  result.set("fields", fields);
  return result;
}
}  // namespace

EMSCRIPTEN_BINDINGS(playground) { emscripten::function("simulate", &simulate); }
