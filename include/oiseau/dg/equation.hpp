// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "oiseau/dg/coefficient.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/vector_field.hpp"

namespace oiseau::dg {

/// @brief First derivatives and undifferentiated field values in linear expressions.
enum class Derivative { Time, X, Y, Z, Value };

/// A field paired with a derivative operator.
struct DifferentialTerm {
  Field field;                               ///< Field to differentiate.
  Derivative derivative = Derivative::Time;  ///< Differentiation variable.
};

/// One weighted term in a linear equation.
struct LinearTerm {
  Field field;                               ///< Field acted on by the term.
  Derivative derivative = Derivative::Time;  ///< Derivative applied to the field.
  double coefficient = 0.0;                  ///< Constant multiplier.
  std::optional<Parameter> parameter{};      ///< Optional material factor.
  std::optional<Coefficient> weight{};       ///< Optional coefficient function.
};

/// A linear combination of scalar fields and their first derivatives.
class LinearExpression {
 public:
  LinearExpression() = default;
  /// Start with a unit coefficient on the derivative.
  explicit LinearExpression(DifferentialTerm term)
      : m_terms{
            {.field = std::move(term.field), .derivative = term.derivative, .coefficient = 1.0}} {}

  /// Return the terms in expression order.
  const std::vector<LinearTerm>& terms() const { return m_terms; }

 private:
  explicit LinearExpression(std::vector<LinearTerm> terms) : m_terms(std::move(terms)) {}

  std::vector<LinearTerm> m_terms;

  friend LinearExpression operator+(const LinearExpression& lhs, const LinearExpression& rhs);
  friend LinearExpression operator+(LinearExpression&& lhs, const LinearExpression& rhs);
  friend LinearExpression operator-(LinearExpression lhs, const LinearExpression& rhs);
  friend LinearExpression operator-(LinearExpression expression);
  friend LinearExpression operator*(Parameter, DifferentialTerm);
  friend LinearExpression operator*(const Coefficient&, LinearExpression);
  friend LinearExpression operator*(double coefficient, LinearExpression expression);
};

inline Field::operator LinearExpression() const {
  return LinearExpression(DifferentialTerm{.field = *this, .derivative = Derivative::Value});
}

inline DifferentialTerm dt(const Field& field) {
  return {.field = field, .derivative = Derivative::Time};
}
inline DifferentialTerm dx(const Field& field) {
  return {.field = field, .derivative = Derivative::X};
}
inline DifferentialTerm dy(const Field& field) {
  return {.field = field, .derivative = Derivative::Y};
}
inline DifferentialTerm dz(const Field& field) {
  return {.field = field, .derivative = Derivative::Z};
}

inline LinearExpression operator+(const LinearExpression& lhs, const LinearExpression& rhs) {
  auto terms = lhs.terms();
  terms.insert(terms.end(), rhs.terms().begin(), rhs.terms().end());
  return LinearExpression(std::move(terms));
}

inline LinearExpression operator+(LinearExpression&& lhs, const LinearExpression& rhs) {
  if (&lhs == &rhs) {
    const auto terms = rhs.terms();
    lhs.m_terms.insert(lhs.m_terms.end(), terms.begin(), terms.end());
    return std::move(lhs);
  }
  lhs.m_terms.insert(lhs.m_terms.end(), rhs.terms().begin(), rhs.terms().end());
  return std::move(lhs);
}

inline LinearExpression operator-(LinearExpression expression) {
  for (auto& term : expression.m_terms) term.coefficient = -term.coefficient;
  return expression;
}

inline LinearExpression operator-(LinearExpression lhs, const LinearExpression& rhs) {
  return std::move(lhs) + (-rhs);
}

inline LinearExpression operator-(DifferentialTerm term) {
  return -LinearExpression(std::move(term));
}

inline LinearExpression operator*(const Coefficient& weight, LinearExpression expression) {
  for (auto& term : expression.m_terms) term.weight = term.weight ? weight * *term.weight : weight;
  return expression;
}
inline LinearExpression operator*(const Coefficient& weight, DifferentialTerm term) {
  return weight * LinearExpression(std::move(term));
}

inline LinearExpression operator*(Parameter parameter, LinearExpression expression) {
  return Coefficient(std::move(parameter)) * std::move(expression);
}
inline LinearExpression operator*(Parameter parameter, DifferentialTerm term) {
  if (term.derivative != Derivative::Time) {
    throw std::invalid_argument("Material parameters require a time derivative");
  }
  LinearExpression expression(std::move(term));
  expression.m_terms.front().parameter = std::move(parameter);
  return expression;
}

inline LinearExpression operator*(double coefficient, LinearExpression expression) {
  if (!std::isfinite(coefficient)) {
    throw std::invalid_argument("Equation coefficient must be finite");
  }
  for (auto& term : expression.m_terms) term.coefficient *= coefficient;
  return expression;
}

inline LinearExpression operator*(LinearExpression expression, double coefficient) {
  return coefficient * std::move(expression);
}

/** @brief Divide all coefficients by a finite, nonzero scalar. */
inline LinearExpression operator/(LinearExpression expression, double divisor) {
  if (!std::isfinite(divisor) || divisor == 0.0) {
    throw std::invalid_argument("Equation divisor must be finite and nonzero");
  }
  return (1.0 / divisor) * std::move(expression);
}

inline LinearExpression operator*(double coefficient, DifferentialTerm term) {
  return coefficient * LinearExpression(std::move(term));
}

inline LinearExpression operator*(DifferentialTerm term, double coefficient) {
  return coefficient * LinearExpression(std::move(term));
}

inline LinearExpression operator+(DifferentialTerm lhs, DifferentialTerm rhs) {
  return LinearExpression(std::move(lhs)) + LinearExpression(std::move(rhs));
}

inline LinearExpression operator-(DifferentialTerm lhs, DifferentialTerm rhs) {
  return LinearExpression(std::move(lhs)) - LinearExpression(std::move(rhs));
}

inline LinearExpression operator+(const LinearExpression& expression, DifferentialTerm term) {
  return expression + LinearExpression(std::move(term));
}

inline LinearExpression operator+(DifferentialTerm term, const LinearExpression& expression) {
  return LinearExpression(std::move(term)) + expression;
}

inline LinearExpression operator-(const LinearExpression& expression, DifferentialTerm term) {
  return expression - LinearExpression(std::move(term));
}

inline LinearExpression operator-(DifferentialTerm term, const LinearExpression& expression) {
  return LinearExpression(std::move(term)) - expression;
}

/// A linear expression for each vector component.
template <std::size_t D>
struct VectorExpression {
  std::array<LinearExpression, D> components;  ///< Scalar expressions in component order.

  /// Access component `i`.
  const LinearExpression& operator[](std::size_t i) const { return components.at(i); }
};

template <std::size_t D>
VectorExpression<D> dt(const VectorField<D>& field) {
  VectorExpression<D> result;
  for (std::size_t i = 0; i < D; ++i) result.components[i] = LinearExpression(dt(field[i]));
  return result;
}

template <std::size_t D>
VectorExpression<D> operator-(VectorExpression<D> expression) {
  for (auto& component : expression.components) component = -std::move(component);
  return expression;
}

/// Out-of-plane curl of an in-plane vector field.
inline LinearExpression curl(const VectorField<2>& u) { return dx(u[1]) - dy(u[0]); }

/// Cartesian curl in x, y, z order.
inline VectorExpression<3> curl(const VectorField<3>& u) {
  return {dy(u[2]) - dz(u[1]), dz(u[0]) - dx(u[2]), dx(u[1]) - dy(u[0])};
}

/** @brief An evolution equation. Primary equations require one nonzero time derivative. */
struct Equation {
  /// Terms normalized as `left-hand side - right-hand side == 0`.
  std::vector<LinearTerm> terms;
  /// A single time derivative on the left identifies the subject even when the RHS reads rates.
  bool explicit_evolution{};

  /// Return the derivative that identifies the evolving field.
  const LinearTerm& evolution_term() const& {
    return explicit_evolution && !terms.empty() ? terms.front() : time_term();
  }
  const LinearTerm& evolution_term() const&& = delete;

  /**
   * @brief Return the time derivative that determines the evolving field.
   * @throws std::invalid_argument If the equation has zero or multiple nonzero time terms.
   */
  const LinearTerm& time_term() const& {
    const LinearTerm* result = nullptr;
    for (const auto& term : terms) {
      if (term.derivative != Derivative::Time || term.coefficient == 0.) continue;
      if (result) throw std::invalid_argument("Multiple time derivatives in one equation");
      result = &term;
    }
    if (!result) throw std::invalid_argument("Missing nonzero time derivative");
    return *result;
  }
  const LinearTerm& time_term() const&& = delete;
};

inline Equation operator==(const LinearExpression& lhs, const LinearExpression& rhs) {
  return Equation{.terms = (lhs - rhs).terms(),
                  .explicit_evolution = lhs.terms().size() == 1 &&
                                        lhs.terms().front().derivative == Derivative::Time};
}

inline Equation operator==(DifferentialTerm lhs, DifferentialTerm rhs) {
  return LinearExpression(std::move(lhs)) == LinearExpression(std::move(rhs));
}

inline Equation operator==(const LinearExpression& lhs, DifferentialTerm rhs) {
  return lhs == LinearExpression(std::move(rhs));
}

inline Equation operator==(DifferentialTerm lhs, const LinearExpression& rhs) {
  return LinearExpression(std::move(lhs)) == rhs;
}

template <std::size_t D>
std::array<Equation, D> operator==(const VectorExpression<D>& lhs, const VectorExpression<D>& rhs) {
  std::array<Equation, D> equations;
  for (std::size_t i = 0; i < D; ++i) equations[i] = lhs[i] == rhs[i];
  return equations;
}

/// A linear, first-order evolution system with one time derivative per field.
///
/// Each equation is normalized internally as `lhs - rhs == 0`. For a
/// system with local terms, field values contribute to the RHS before material scaling.
/// For a conservative system `du/dt + div(F) = 0`, `flux_coefficient` returns the
/// coefficient of a field in the corresponding directional flux.
///
/// For example:
/// ```cpp
/// Field Ez{"Ez"}, Hx{"Hx"}, Hy{"Hy"};
/// EquationSystem tm({Ez, Hx, Hy}, {
///     epsilon * dt(Ez) == dx(Hy) - dy(Hx),
///     mu * dt(Hx) == -dy(Ez),
///     mu * dt(Hy) == dx(Ez),
/// });
/// ```
class EquationSystem {
 public:
  /// Pair scalar fields with their evolution equations.
  EquationSystem(std::initializer_list<Field> fields, std::initializer_list<Equation> equations)
      : EquationSystem(std::vector<Field>(fields), std::vector<Equation>(equations)) {}

  /// Flatten vector fields and equations in component order.
  template <std::size_t D>
  EquationSystem(std::initializer_list<VectorField<D>> fields,
                 std::initializer_list<std::array<Equation, D>> equations) {
    m_fields.reserve(D * fields.size());
    m_equations.reserve(D * equations.size());
    for (const auto& field : fields) {
      const auto& components = field.components();
      m_fields.insert(m_fields.end(), components.begin(), components.end());
    }
    for (const auto& equation : equations) {
      m_equations.insert(m_equations.end(), equation.begin(), equation.end());
    }
    validate();
  }

  /// Take ownership of the fields and validate the equations.
  EquationSystem(std::vector<Field> fields, std::vector<Equation> equations)
      : m_fields(std::move(fields)), m_equations(std::move(equations)) {
    validate();
  }

  /// Return the fields in state order.
  std::span<const Field> fields() const { return m_fields; }
  /// Return the equations in declaration order.
  std::span<const Equation> equations() const { return m_equations; }

  /// Position of a field in states whose last axis follows `fields()` order.
  std::size_t field_index(const Field& field) const {
    const auto found = std::ranges::find_if(
        m_fields, [&field](const Field& candidate) { return candidate.same_as(field); });
    if (found != m_fields.end()) return static_cast<std::size_t>(found - m_fields.begin());
    throw std::invalid_argument("Equation references field '" + field.name() +
                                "' that is not declared in the system");
  }

  /// One optional material coefficient per field, in state order.
  std::vector<std::optional<Parameter>> time_parameters() const {
    std::vector<std::optional<Parameter>> parameters(m_fields.size());
    for (const auto& equation : m_equations) {
      for (const auto& term : equation.terms) {
        if (term.parameter && term.coefficient != 0.0) {
          parameters[field_index(term.field)] = term.parameter;
        }
      }
    }
    return parameters;
  }

  /// Symbolic time factors are applied separately to the assembled cell residual.
  /// Coefficient in the conservative flux for `derivative` in this equation.
  double flux_coefficient(const Field& equation_field, Derivative derivative,
                          const Field& flux_field) const {
    if (derivative == Derivative::Time || derivative == Derivative::Value) {
      throw std::invalid_argument("Expected a spatial flux direction");
    }
    const auto equation_index = field_index(equation_field);
    (void)field_index(flux_field);
    const auto& equation = m_equations[m_equation_for_field[equation_index]];
    double time_coefficient = 0.0;
    double spatial_coefficient = 0.0;
    for (const auto& term : equation.terms) {
      if (term.derivative == Derivative::Time && term.field.same_as(equation_field)) {
        time_coefficient += term.coefficient;
      } else if (term.derivative == derivative && term.field.same_as(flux_field)) {
        spatial_coefficient += term.coefficient;
      }
    }
    return spatial_coefficient / time_coefficient;
  }

 private:
  void validate() {
    if (m_fields.empty() || m_fields.size() < m_equations.size()) {
      throw std::invalid_argument("EquationSystem requires one equation for each declared field");
    }
    const std::span<const Field> declared_fields(m_fields);
    for (std::size_t i = 0; i < m_fields.size(); ++i) {
      if (std::ranges::any_of(declared_fields.subspan(i + 1), [this, i](const Field& candidate) {
            return m_fields[i].same_as(candidate);
          })) {
        throw std::invalid_argument("EquationSystem contains a field more than once");
      }
    }

    std::vector<bool> has_evolution_equation(m_fields.size(), false);
    m_equation_for_field.assign(m_fields.size(), 0);
    for (std::size_t equation_index = 0; equation_index < m_equations.size(); ++equation_index) {
      const auto& equation = m_equations[equation_index];
      for (const auto& term : equation.terms) {
        if (!std::isfinite(term.coefficient)) {
          throw std::invalid_argument("Equation coefficient must be finite");
        }
        if (term.weight && term.derivative != Derivative::Value) {
          throw std::invalid_argument("Spatial weights require a local value in primary equations");
        }
        if (term.parameter && term.derivative != Derivative::Time) {
          throw std::invalid_argument("Material parameters require a time derivative");
        }
        (void)field_index(term.field);
      }
      const auto& target = equation.time_term().field;
      const auto target_index = field_index(target);
      if (has_evolution_equation[target_index]) {
        throw std::invalid_argument("EquationSystem has multiple evolution equations for field '" +
                                    target.name() + "'");
      }
      has_evolution_equation[target_index] = true;
      m_equation_for_field[target_index] = equation_index;
    }
    if (std::ranges::find(has_evolution_equation, false) != has_evolution_equation.end()) {
      throw std::invalid_argument("EquationSystem is missing an evolution equation for a field");
    }
  }

  std::vector<Field> m_fields;
  std::vector<Equation> m_equations;
  std::vector<std::size_t> m_equation_for_field;
};

}  // namespace oiseau::dg
