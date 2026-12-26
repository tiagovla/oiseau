// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/material.hpp"
#include "oiseau/dg/problem.hpp"
#include "oiseau/dg/tensor.hpp"
#include "oiseau/dg/vector_field.hpp"

namespace oiseau {
namespace {

using dg::Derivative;
using dg::dt;
using dg::dx;
using dg::dy;
using dg::dz;
using dg::Equation;
using dg::EquationSystem;
using dg::Field;

TEST(test_dg_equation, tm_maxwell_flux_matrices_follow_declared_field_order) {
  constexpr double epsilon = 2.0;
  constexpr double mu = 4.0;
  Field Ez{"Ez"}, Hx{"Hx"}, Hy{"Hy"};
  EquationSystem equations({Ez, Hx, Hy}, {
                                             epsilon * dt(Ez) == dx(Hy) - dy(Hx),
                                             mu * dt(Hx) == -dy(Ez),
                                             mu * dt(Hy) == dx(Ez),
                                         });

  const std::array<Field, 3> fields = {Ez, Hx, Hy};
  const std::array<std::array<double, 3>, 3> expected_x = {
      {{0.0, 0.0, -0.5}, {0.0, 0.0, 0.0}, {-0.25, 0.0, 0.0}}};
  const std::array<std::array<double, 3>, 3> expected_y = {
      {{0.0, 0.5, 0.0}, {0.25, 0.0, 0.0}, {0.0, 0.0, 0.0}}};

  EXPECT_EQ(equations.field_index(Ez), 0);
  EXPECT_EQ(equations.field_index(Hx), 1);
  EXPECT_EQ(equations.field_index(Hy), 2);
  for (std::size_t row = 0; row < fields.size(); ++row) {
    for (std::size_t column = 0; column < fields.size(); ++column) {
      EXPECT_DOUBLE_EQ(equations.flux_coefficient(fields[row], Derivative::X, fields[column]),
                       expected_x[row][column]);
      EXPECT_DOUBLE_EQ(equations.flux_coefficient(fields[row], Derivative::Y, fields[column]),
                       expected_y[row][column]);
    }
  }
}

TEST(test_dg_equation, curl_uses_cartesian_orientation_and_original_field_handles) {
  const Field x{"x"}, y{"y"}, z{"z"};
  const dg::VectorField v{x, y, z};
  const auto copy = v;
  EXPECT_TRUE(copy.components()[1].same_as(y));
  EXPECT_THROW((dg::VectorField{x, x}), std::invalid_argument);

  const auto c = curl(v);
  const EquationSystem system({x, y, z}, {dt(x) == c[0], dt(y) == c[1], dt(z) == c[2]});
  constexpr std::array axes{Derivative::X, Derivative::Y, Derivative::Z};
  for (std::size_t i = 0; i < 3; ++i) {
    const auto j = (i + 1) % 3;
    const auto k = (i + 2) % 3;
    EXPECT_DOUBLE_EQ(system.flux_coefficient(v[i], axes[j], v[k]), -1.);
    EXPECT_DOUBLE_EQ(system.flux_coefficient(v[i], axes[k], v[j]), 1.);
  }

  const EquationSystem planar(
      {x, y, z}, {dt(x) == dy(z), dt(y) == -dx(z), dt(z) == curl(dg::VectorField{x, y})});
  EXPECT_DOUBLE_EQ(planar.flux_coefficient(x, Derivative::Y, z), -1.);
  EXPECT_DOUBLE_EQ(planar.flux_coefficient(y, Derivative::X, z), 1.);
  EXPECT_DOUBLE_EQ(planar.flux_coefficient(z, Derivative::X, y), -1.);
  EXPECT_DOUBLE_EQ(planar.flux_coefficient(z, Derivative::Y, x), 1.);
}

TEST(test_dg_equation, vector_maxwell_equations_preserve_component_order_and_signs) {
  const Field ex{"Ex"}, ey{"Ey"}, ez{"Ez"}, hx{"Hx"}, hy{"Hy"}, hz{"Hz"};
  const dg::VectorField E{ex, ey, ez}, H{hx, hy, hz};
  const EquationSystem system({E, H}, {dt(E) == curl(H), dt(H) == -curl(E)});
  ASSERT_EQ(system.equations().size(), 6);
  constexpr std::array axes{Derivative::X, Derivative::Y, Derivative::Z};
  for (std::size_t i = 0; i < 3; ++i) {
    const auto j = (i + 1) % 3;
    const auto k = (i + 2) % 3;
    EXPECT_EQ(system.field_index(E[i]), i);
    EXPECT_EQ(system.field_index(H[i]), i + 3);
    EXPECT_DOUBLE_EQ(system.flux_coefficient(E[i], axes[j], H[k]), -1.);
    EXPECT_DOUBLE_EQ(system.flux_coefficient(H[i], axes[j], E[k]), 1.);
  }
  EXPECT_THROW(EquationSystem({E, E}, {dt(E) == curl(E)}), std::invalid_argument);
}

TEST(test_dg_material, resolves_scalar_and_tensor_parameters_by_identity) {
  const dg::TensorParameter<2> epsilon{"epsilon"};
  const dg::TensorParameter<3> mu{"mu"};
  const dg::Parameter scalar{"scalar"};
  const auto copy = epsilon;
  const dg::Material material{
      {scalar, 2.}, {epsilon, {{4., -1.}, {-1., 2.}}}, {mu, dg::Tensor<3>::identity()}};
  EXPECT_DOUBLE_EQ(material[scalar], 2.);
  EXPECT_DOUBLE_EQ(material[copy][0][1], -1.);
  EXPECT_DOUBLE_EQ(material[mu][2][2], 1.);
  EXPECT_DOUBLE_EQ(material[mu][0][1], 0.);
  EXPECT_THROW(material[dg::TensorParameter<2>{"epsilon"}], std::invalid_argument);
  EXPECT_THROW((dg::Material{{epsilon, material[epsilon]}, {copy, material[copy]}}),
               std::invalid_argument);

  const Field u{"u"};
  dg::Problem problem(EquationSystem({u}, {dt(u) == dx(u)}));
  problem.material(material);
  EXPECT_NE(problem.describe().find("epsilon = [[4, -1], [-1, 2]]"), std::string::npos);
}

TEST(test_dg_material, rejects_invalid_material_tensors) {
  const auto inf = std::numeric_limits<double>::infinity();
  EXPECT_THROW((dg::Tensor<2>{{1., 0.}}), std::invalid_argument);
  EXPECT_THROW((dg::Tensor<2>{{1.}, {0., 1.}}), std::invalid_argument);
  EXPECT_THROW((dg::Tensor<2>{{1., 0.}, {1., 1.}}), std::invalid_argument);
  EXPECT_THROW((dg::Tensor<2>{{1., inf}, {inf, 1.}}), std::invalid_argument);
  EXPECT_THROW((dg::Tensor<2>{{1., 1.}, {1., 1.}}), std::invalid_argument);
  EXPECT_THROW((dg::Tensor<3>{{1., 0., 0.}, {0., 1., 2.}, {0., 2., 1.}}), std::invalid_argument);
}

TEST(test_dg_equation, maps_equations_to_fields_when_equation_order_differs) {
  Field u{"u"}, v{"v"};
  EquationSystem equations({u, v}, {dt(v) == dz(u), dt(u) == dx(v)});

  EXPECT_EQ(equations.field_index(u), 0);
  EXPECT_EQ(equations.field_index(v), 1);
  EXPECT_DOUBLE_EQ(equations.flux_coefficient(u, Derivative::X, v), -1.0);
  EXPECT_DOUBLE_EQ(equations.flux_coefficient(v, Derivative::Z, u), -1.0);
}

TEST(test_dg_equation, combines_spatial_terms_and_divides_by_time_coefficient) {
  Field u{"u"}, v{"v"};
  EquationSystem equations({u, v}, {
                                       2.0 * dt(u) == 3.0 * dx(v) - dy(u) + dx(v),
                                       4.0 * dt(v) == -dy(u),
                                   });

  EXPECT_DOUBLE_EQ(equations.flux_coefficient(u, Derivative::X, v), -2.0);
  EXPECT_DOUBLE_EQ(equations.flux_coefficient(u, Derivative::Y, u), 0.5);
  EXPECT_DOUBLE_EQ(equations.flux_coefficient(v, Derivative::Y, u), 0.25);
}

TEST(test_dg_equation, rvalue_addition_handles_same_expression_as_both_operands) {
  Field u{"u"}, v{"v"};
  auto expression = dt(u) + dx(v);

  const auto doubled = std::move(expression) + expression;

  ASSERT_EQ(doubled.terms().size(), 4);
  EXPECT_TRUE(doubled.terms()[0].field.same_as(u));
  EXPECT_EQ(doubled.terms()[0].derivative, Derivative::Time);
  EXPECT_DOUBLE_EQ(doubled.terms()[0].coefficient, 1.0);
  EXPECT_TRUE(doubled.terms()[1].field.same_as(v));
  EXPECT_EQ(doubled.terms()[1].derivative, Derivative::X);
  EXPECT_DOUBLE_EQ(doubled.terms()[1].coefficient, 1.0);
  EXPECT_TRUE(doubled.terms()[2].field.same_as(u));
  EXPECT_EQ(doubled.terms()[2].derivative, Derivative::Time);
  EXPECT_DOUBLE_EQ(doubled.terms()[2].coefficient, 1.0);
  EXPECT_TRUE(doubled.terms()[3].field.same_as(v));
  EXPECT_EQ(doubled.terms()[3].derivative, Derivative::X);
  EXPECT_DOUBLE_EQ(doubled.terms()[3].coefficient, 1.0);
}

TEST(test_dg_equation, rejects_empty_or_mismatched_field_and_equation_lists) {
  Field u{"u"};

  EXPECT_THROW((EquationSystem(std::vector<Field>{}, std::vector<Equation>{})),
               std::invalid_argument);
  EXPECT_THROW((EquationSystem(std::vector<Field>{u}, std::vector<Equation>{})),
               std::invalid_argument);
}

TEST(test_dg_equation, rejects_duplicate_fields_and_undeclared_references) {
  Field u{"u"}, v{"v"};

  EXPECT_THROW((EquationSystem({u, u}, {dt(u) == dx(u), dt(u) == dy(u)})), std::invalid_argument);
  EXPECT_THROW((EquationSystem({u}, {dt(u) == dx(v)})), std::invalid_argument);
}

TEST(test_dg_equation, requires_exactly_one_nonzero_time_derivative_per_equation) {
  Field u{"u"}, v{"v"};

  EXPECT_THROW((EquationSystem({u}, {dx(u) == dy(u)})), std::invalid_argument);
  EXPECT_THROW((EquationSystem({u}, {0.0 * dt(u) == dx(u)})), std::invalid_argument);
  EXPECT_THROW((EquationSystem({u, v}, {dt(u) + dt(v) == dx(u), dt(v) == dx(v)})),
               std::invalid_argument);
}

TEST(test_dg_equation, rejects_missing_evolution_equation_for_a_field) {
  Field u{"u"}, v{"v"};

  EXPECT_THROW((void)EquationSystem({u, v}, {dt(u) == dx(v)}), std::invalid_argument);
}

TEST(test_dg_equation, rejects_multiple_evolution_equations_for_one_field) {
  Field u{"u"}, v{"v"};

  EXPECT_THROW((EquationSystem({u, v}, {dt(u) == dx(v), dt(u) == dy(v)})), std::invalid_argument);
}

TEST(test_dg_equation, rejects_nonfinite_coefficients) {
  Field u{"u"};
  const auto infinity = std::numeric_limits<double>::infinity();

  EXPECT_THROW(infinity * dt(u), std::invalid_argument);

  Equation equation;
  equation.terms.push_back({.field = u, .derivative = Derivative::Time, .coefficient = infinity});
  EXPECT_THROW((EquationSystem(std::vector<Field>{u}, std::vector<Equation>{equation})),
               std::invalid_argument);
}

TEST(test_dg_equation, field_identity_and_flux_direction_are_validated) {
  Field u{"u"}, another_u_with_same_name{"u"};
  EquationSystem equations({u}, {dt(u) == dx(u)});

  EXPECT_THROW(equations.field_index(another_u_with_same_name), std::invalid_argument);
  EXPECT_THROW(equations.flux_coefficient(another_u_with_same_name, Derivative::X, u),
               std::invalid_argument);
  EXPECT_THROW(equations.flux_coefficient(u, Derivative::X, another_u_with_same_name),
               std::invalid_argument);
  EXPECT_THROW(equations.flux_coefficient(u, Derivative::Time, u), std::invalid_argument);
}

}  // namespace
}  // namespace oiseau
