// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/physics/pml.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace oiseau::dg::physics {
namespace {
struct Component {
  Field field;
  std::size_t axis;
  std::optional<Parameter> parameter;
};

LinearExpression displacement(const Component& component, const EquationSystem& system) {
  const auto& u = component.field;
  const auto equation = std::ranges::find_if(
      system.equations(), [&](const Equation& eq) { return eq.time_term().field.same_as(u); });
  if (equation == system.equations().end()) throw std::invalid_argument("Unknown UPML field");
  const auto& mass = equation->time_term();
  if (mass.coefficient <= 0. ||
      (component.parameter &&
       (!mass.parameter || !component.parameter->same_as(*mass.parameter)))) {
    throw std::invalid_argument("Inconsistent UPML time coefficient");
  }
  auto total = mass.coefficient * u;
  if (mass.parameter) total = *mass.parameter * total;
  return total;
}

template <std::size_t D, class E, class H>
Layer make_layer(const EquationSystem& system, const UPML<D, E, H>& config,
                 const std::vector<Component>& components) {
  const auto& [electric, magnetic, epsilon, mu, lower, upper, thickness, maximum, order] = config;
  if (!std::isfinite(thickness) || thickness <= 0. || !std::isfinite(maximum) || maximum < 0. ||
      order == 0) {
    throw std::invalid_argument("Invalid UPML thickness, damping or order");
  }
  for (std::size_t i = 0; i < D; ++i) {
    if (!std::isfinite(lower[i]) || !std::isfinite(upper[i]) || lower[i] >= upper[i]) {
      throw std::invalid_argument("Invalid UPML interior bounds");
    }
  }
  for (std::size_t i = 0; i < components.size(); ++i) {
    if (std::ranges::any_of(std::span(components).first(i), [&](const Component& other) {
          return components[i].field.same_as(other.field);
        })) {
      throw std::invalid_argument("Duplicate UPML component");
    }
  }

  std::vector<Coefficient> sigma;
  const std::size_t axes = D == 1 ? 1 : 3;
  sigma.reserve(axes);
  for (std::size_t axis = 0; axis < axes; ++axis) {
    sigma.emplace_back([=](Coefficient::Point x, const Material&) {
      if (x.size() != D) throw std::invalid_argument("UPML dimension does not match space");
      if (axis >= D) return 0.;
      const double distance = std::max(lower[axis] - x[axis], x[axis] - upper[axis]);
      return maximum * std::pow(std::clamp(distance / thickness, 0., 1.), order);
    });
  }
  Layer layer;
  for (const auto& component : components) {
    const auto& u = component.field;
    auto total = displacement(component, system);
    if constexpr (D == 1) {
      layer.couplings.push_back({.target = u, .contribution = -sigma[0] * total});
      layer.components.push_back({.target = u, .damping = sigma[0]});
    } else {
      // (s+sj)(s+sk)/(s+si) = s + a - b/(s+si) acts on the full D or B.
      const auto i = component.axis;
      const auto& si = sigma[i];
      const auto& sj = sigma[(i + 1) % 3];
      const auto& sk = sigma[(i + 2) % 3];
      const auto a = sj + sk - si;
      const auto b = si * a - sj * sk;
      const Field memory{"K_" + u.name()};
      layer.fields.push_back(memory);
      layer.equations.push_back(dt(memory) == -si * memory + b * total);
      layer.couplings.push_back({.target = u, .contribution = memory - a * total});
      layer.components.push_back({.target = u, .damping = a, .memory = std::pair{memory, b}});
    }
  }
  return layer;
}
}  // namespace

ADE couple(const Field& target, const Field& polarization, const Layer& layer) {
  const auto component = std::ranges::find_if(
      layer.components, [&](const auto& c) { return c.target.same_as(target); });
  if (component == layer.components.end()) {
    throw std::invalid_argument("Pole target is absent from UPML");
  }
  ADE overlap;
  overlap.couplings.push_back(
      {.target = target, .contribution = -component->damping * polarization});
  if (component->memory) {
    const auto& [memory, b] = *component->memory;
    overlap.couplings.push_back({.target = memory, .contribution = b * polarization});
  }
  return overlap;
}

ADE couple(const Pole& pole, const Layer& layer) {
  if (!pole.current) return couple(pole.target, pole.response, layer);
  const Field p{"P_" + pole.target.name()};
  auto overlap = couple(pole.target, p, layer);
  overlap.fields.push_back(p);
  overlap.equations.push_back(dt(p) == pole.response);
  return overlap;
}

Layer upml_1d(const EquationSystem& system, const UPML<1, Field, Field>& c) {
  return make_layer(system, c,
                    {{.field = c.electric, .axis = 1, .parameter = c.epsilon},
                     {.field = c.magnetic, .axis = 2, .parameter = c.mu}});
}
Layer upml_tm(const EquationSystem& system, const UPML<2, Field, FieldPair>& c) {
  return make_layer(system, c,
                    {{.field = c.electric, .axis = 2, .parameter = c.epsilon},
                     {.field = c.magnetic[0], .axis = 0, .parameter = c.mu},
                     {.field = c.magnetic[1], .axis = 1, .parameter = c.mu}});
}
Layer upml_te(const EquationSystem& system, const UPML<2, FieldPair, Field>& c) {
  return make_layer(system, c,
                    {{.field = c.electric[0], .axis = 0, .parameter = c.epsilon},
                     {.field = c.electric[1], .axis = 1, .parameter = c.epsilon},
                     {.field = c.magnetic, .axis = 2, .parameter = c.mu}});
}
Layer upml_3d(const EquationSystem& system, const UPML<3, FieldTriple, FieldTriple>& c) {
  std::vector<Component> components;
  for (std::size_t i = 0; i < 3; ++i) {
    components.push_back({.field = c.electric[i], .axis = i, .parameter = c.epsilon});
  }
  for (std::size_t i = 0; i < 3; ++i) {
    components.push_back({.field = c.magnetic[i], .axis = i, .parameter = c.mu});
  }
  return make_layer(system, c, components);
}
}  // namespace oiseau::dg::physics
