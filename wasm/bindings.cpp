// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <emscripten/bind.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau.hpp"

namespace {
using namespace emscripten;
using namespace oiseau::dg;
using oiseau::mesh::CellKind;
using oiseau::mesh::CellType;
using oiseau::mesh::Mesh;
using oiseau::mesh::Topology;
using State = solver::State;
using Expr = LinearExpression;

unsigned checked_unsigned(double number, unsigned minimum, const char* message) {
  if (!std::isfinite(number) || number < minimum || number > std::numeric_limits<unsigned>::max() ||
      std::trunc(number) != number) {
    throw std::invalid_argument(message);
  }
  return static_cast<unsigned>(number);
}

unsigned polynomial_order(double order) {
  return checked_unsigned(order, 1, "Expected a positive integer polynomial order");
}

std::shared_ptr<Mesh> mesh_from_arrays(const val& points, const val& cells, const val& kinds) {
  if (points["length"].as<unsigned>() == 0) throw std::invalid_argument("Expected mesh vertices");
  const auto dimension = points[0u]["length"].as<unsigned>();
  if (dimension < 1 || dimension > 2) throw std::invalid_argument("Expected 1D or 2D points");
  std::vector<double> vertices;
  vertices.reserve(points["length"].as<unsigned>() * dimension);
  for (const auto& point : vecFromJSArray<val>(points)) {
    auto coordinates = vecFromJSArray<double>(point);
    if (coordinates.size() != dimension) {
      throw std::invalid_argument("Inconsistent point dimension");
    }
    vertices.insert(vertices.end(), coordinates.begin(), coordinates.end());
  }
  std::vector<std::vector<std::size_t>> connectivity;
  for (const auto& cell : vecFromJSArray<val>(cells)) {
    auto& indices = connectivity.emplace_back();
    std::ranges::transform(
        vecFromJSArray<double>(cell), std::back_inserter(indices), [](double index) {
          return checked_unsigned(index, 0, "Expected a nonnegative integer vertex index");
        });
  }
  std::vector<CellType> types;
  std::ranges::transform(vecFromJSArray<CellKind>(kinds), std::back_inserter(types),
                         oiseau::mesh::get_cell_type);
  return std::make_shared<Mesh>(Topology(std::move(connectivity), std::move(types)),
                                oiseau::mesh::Geometry(std::move(vertices), dimension));
}

val snapshot(const xt::xarray<double>& array) {
  auto copy = val(typed_memory_view(array.size(), array.data())).call<val>("slice");
  copy.set("shape", val::array(array.shape().begin(), array.shape().end()));
  return copy;
}

// Space and LinearDG borrow their inputs. Retain them for the lifetime of the JS handle.
struct BoundSpace {
  std::shared_ptr<Mesh> mesh;
  Space space;

  static std::shared_ptr<BoundSpace> create(std::shared_ptr<Mesh> mesh, val order) {
    if (order.isNumber()) {
      return std::make_shared<BoundSpace>(mesh, Space(*mesh, polynomial_order(order.as<double>())));
    }

    std::vector<unsigned> orders;
    std::ranges::transform(vecFromJSArray<double>(order), std::back_inserter(orders),
                           polynomial_order);
    return std::make_shared<BoundSpace>(mesh, Space(*mesh, orders));
  }

  val group_nodes() const {
    auto result = val::array();
    for (const auto& group : space.element_groups()) {
      result.call<void>("push", snapshot(group.nodes));
    }
    return result;
  }
};

template <std::size_t D>
struct BoundSolver {
  using Solver = solver::LinearDG<D>;
  std::shared_ptr<BoundSpace> owner;
  Solver solver;

  static typename Solver::Policies make_policies(const val& options) {
    const auto speed = options["wave_speed"].as<double>();
    if (!std::isfinite(speed) || speed <= 0) {
      throw std::invalid_argument("Expected positive wave_speed");
    }

    typename Solver::Policies policies;
    policies.flux = Solver::rusanov([speed](const auto&) { return speed; });
    if (options["match_nonconforming"].isTrue()) policies.face_matching = FaceMatching::Geometric;

    const auto boundary = options["boundary_state"];
    if (!boundary.isUndefined() && !boundary.isNull()) {
      policies.boundary_state = [boundary](auto interior, const auto& normal, auto exterior) {
        const auto result = boundary(val::array(interior.begin(), interior.end()),
                                     val::array(normal.begin(), normal.end()));
        auto values = vecFromJSArray<double>(result);
        if (values.size() != exterior.size()) {
          throw std::invalid_argument("Expected one boundary value per field");
        }
        std::ranges::copy(values, exterior.begin());
      };
    }
    return policies;
  }

  static std::shared_ptr<BoundSolver> create(std::shared_ptr<BoundSpace> owner,
                                             const EquationSystem& system, const val& options) {
    return std::make_shared<BoundSolver>(owner,
                                         Solver(owner->space, system, make_policies(options)));
  }

  std::shared_ptr<State> zero_state() const { return std::make_shared<State>(solver.zero_state()); }

  std::shared_ptr<State> rhs(double time, const State& state) const {
    return std::make_shared<State>(solver.rhs(time, state));
  }

  std::shared_ptr<State> initial_state(const Field& field, val value) const {
    return std::make_shared<State>(solver.initial_state(
        field, [value](auto... x) { return value(x...).template as<double>(); }));
  }

  std::shared_ptr<State> run_rk4(const State& initial, double time, double step,
                                 double count) const {
    const auto steps = checked_unsigned(count, 0, "Expected a nonnegative integer step count");
    auto state = std::make_shared<State>(initial);
    oiseau::time::RK4 rk4;
    oiseau::time::run(rk4, solver, *state, time, step, steps);
    return state;
  }

  static void bind(const char* name, const char* ptr) {
    class_<BoundSolver>(name)
        .smart_ptr_constructor(ptr, &create)
        .function("initial_state", &BoundSolver::initial_state)
        .function("zero_state", &BoundSolver::zero_state)
        .function("rhs", &BoundSolver::rhs)
        .function("run_rk4", &BoundSolver::run_rk4);
  }
};

val state_groups(const State& state) {
  auto groups = val::array();
  for (const auto& group : state.groups) groups.call<void>("push", snapshot(group));
  return groups;
}

std::shared_ptr<EquationSystem> equation_system(const val& fields, const val& equations) {
  return std::make_shared<EquationSystem>(vecFromJSArray<Field>(fields),
                                          vecFromJSArray<Equation>(equations));
}
}  // namespace

EMSCRIPTEN_BINDINGS(oiseau) {
  enum_<CellKind>("CellKind")
      .value("Interval", CellKind::Interval)
      .value("Triangle", CellKind::Triangle)
      .value("Quadrilateral", CellKind::Quadrilateral);
  class_<Mesh>("Mesh").smart_ptr_constructor("MeshPtr", &mesh_from_arrays);
  class_<BoundSpace>("Space")
      .smart_ptr_constructor("SpacePtr", &BoundSpace::create)
      .property("group_nodes", &BoundSpace::group_nodes);

  class_<Field>("Field")
      .smart_ptr_constructor(
          "FieldPtr", +[](std::string name) { return std::make_shared<Field>(std::move(name)); })
      .property("name", &Field::name);
  class_<Equation>("Equation").smart_ptr<std::shared_ptr<Equation>>("EquationPtr");
  class_<Expr>("LinearExpression")
      .smart_ptr<std::shared_ptr<Expr>>("ExpressionPtr")
      .function("add", optional_override([](const Expr& a, const Expr& b) {
                  return std::make_shared<Expr>(a + b);
                }))
      .function("sub", optional_override([](const Expr& a, const Expr& b) {
                  return std::make_shared<Expr>(a - b);
                }))
      .function("mul", optional_override(
                           [](const Expr& a, double b) { return std::make_shared<Expr>(a * b); }))
      .function("neg", optional_override([](const Expr& a) { return std::make_shared<Expr>(-a); }))
      .function("eq", optional_override([](const Expr& a, const Expr& b) {
                  return std::make_shared<Equation>(a == b);
                }));
  function("dt", +[](const Field& f) { return std::make_shared<Expr>(dt(f)); });
  function("dx", +[](const Field& f) { return std::make_shared<Expr>(dx(f)); });
  function("dy", +[](const Field& f) { return std::make_shared<Expr>(dy(f)); });
  function("value", +[](const Field& f) { return std::make_shared<Expr>(f); });
  class_<EquationSystem>("EquationSystem")
      .smart_ptr_constructor("EquationSystemPtr", &equation_system)
      .function("field_index", &EquationSystem::field_index);

  class_<State>("State")
      .smart_ptr<std::shared_ptr<State>>("StatePtr")
      .property("groups", &state_groups);

  BoundSolver<1>::bind("LinearDG1D", "LinearDG1DPtr");
  BoundSolver<2>::bind("LinearDG2D", "LinearDG2DPtr");
}
