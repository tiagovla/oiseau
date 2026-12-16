// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/detail/local_compiler.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace oiseau::dg::solver::detail {
namespace {
using Term = LocalOperation::Term;
using Reference = LocalReference;

std::optional<std::size_t> find_field(std::span<const Field> fields, const Field& field) {
  const auto match = std::ranges::find_if(fields, [&](const Field& f) { return f.same_as(field); });
  if (match == fields.end()) return std::nullopt;
  return static_cast<std::size_t>(match - fields.begin());
}

double checked(double value) {
  if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite local equation coefficient");
  return value;
}

struct EvolutionEquation {
  Field target;
  double mass;
  std::vector<LinearTerm> rhs;
};

EvolutionEquation normalize(const Equation& equation) {
  const auto& time = equation.evolution_term();
  if (time.derivative != Derivative::Time || time.parameter || time.weight ||
      time.coefficient == 0.) {
    throw std::invalid_argument("Invalid auxiliary time derivative");
  }
  EvolutionEquation result{.target = time.field, .mass = checked(time.coefficient), .rhs = {}};
  for (const auto& term : equation.terms) {
    if (&term == &time || term.coefficient == 0.) continue;
    result.rhs.push_back(term);
    result.rhs.back().coefficient *= -1.;
  }
  return result;
}

struct Samples {
  const Space::ElementGroup& group;
  std::span<const std::size_t> rows;
  const MaterialMap& materials;
  std::vector<std::pair<Coefficient, Term>> cache{};

  Term sample(const Coefficient& weight) {
    for (const auto& [key, term] : cache) {
      if (key.same_as(weight)) return term;
    }
    auto values = std::make_shared<std::vector<double>>();
    const auto& nodes = group.nodes;
    values->reserve(rows.size() * nodes.shape()[1]);
    for (const auto row : rows) {
      const auto& material = materials.at(group.cell_indices[row]);
      for (std::size_t n = 0; n < nodes.shape()[1]; ++n) {
        values->push_back(checked(weight({&nodes(row, n, 0), nodes.shape()[2]}, material)));
      }
    }
    Term term{.source = {}, .coefficient = 1.};
    if (std::ranges::all_of(*values, [&](double x) { return x == values->front(); })) {
      term.coefficient = values->front();
    } else {
      term.samples = std::move(values);
    }
    cache.emplace_back(weight, term);
    return term;
  }
};

Term multiply(Term term, const Term& factor) {
  term.coefficient = checked(term.coefficient * factor.coefficient);
  if (!term.samples) {
    term.samples = factor.samples;
  } else if (factor.samples) {
    auto product = std::make_shared<std::vector<double>>(*term.samples);
    for (std::size_t n = 0; n < product->size(); ++n) {
      (*product)[n] = checked((*product)[n] * (*factor.samples)[n]);
    }
    term.samples = std::move(product);
  }
  return term;
}

void add(std::vector<Term>& row, Term term) {
  if (term.coefficient == 0.) return;
  const auto existing = std::ranges::find_if(
      row, [&](const Term& t) { return t.source == term.source && t.samples == term.samples; });
  if (existing == row.end()) {
    row.push_back(std::move(term));
  } else {
    existing->coefficient = checked(existing->coefficient + term.coefficient);
    if (existing->coefficient == 0.) row.erase(existing);
  }
}

struct Row {
  LocalOperation values;
  double mass = 1.;
  std::vector<Term> rates{};
  enum class Status { Pending, Visiting, Complete };
  Status status = Status::Pending;
};

struct Assembly {
  const EquationSystem& primary;
  std::span<const ADE* const> models;
  Samples samples;
  std::vector<Row> rows{};
  std::vector<std::size_t> offsets{};

  Reference resolve(const Field& field, std::size_t owner) const {
    if (auto i = find_field(primary.fields(), field)) return {.slot = 0, .field = *i};
    // Local references remain unambiguous when the same model is registered twice.
    if (owner) {
      if (auto i = find_field(models[owner - 1]->fields, field)) {
        return {.slot = owner, .field = *i};
      }
    }
    std::optional<Reference> match;
    for (std::size_t i = 0; i < models.size(); ++i) {
      if (auto index = find_field(models[i]->fields, field)) {
        if (match) throw std::invalid_argument("Ambiguous auxiliary field " + field.name());
        match = Reference{.slot = i + 1, .field = *index};
      }
    }
    if (!match) throw std::invalid_argument("Inactive auxiliary field " + field.name());
    return *match;
  }

  void append(Row& row, const LinearTerm& t, std::size_t owner, double sign = 1.) {
    if (t.coefficient == 0.) return;
    const auto source = resolve(t.field, owner);
    const bool rate = t.derivative == Derivative::Time;
    if (t.parameter || (rate && !source.slot) || (!rate && t.derivative != Derivative::Value)) {
      throw std::invalid_argument("Expected a local field or auxiliary rate");
    }
    Term term = t.weight ? samples.sample(*t.weight) : Term{.source = {}, .coefficient = 1.};
    term.source = source;
    term.coefficient = checked(term.coefficient * checked(sign * t.coefficient / row.mass));
    add(rate ? row.rates : row.values.terms, std::move(term));
  }

  Row& get(Reference ref) { return rows[offsets[ref.slot] + ref.field]; }

  void declare(std::span<const Field> fields) {
    const auto slot = offsets.size();
    offsets.push_back(rows.size());
    for (std::size_t j = 0; j < fields.size(); ++j) {
      if (slot &&
          (find_field(primary.fields(), fields[j]) || find_field(fields.first(j), fields[j]))) {
        throw std::invalid_argument("Duplicate or primary field declared as auxiliary");
      }
      rows.push_back({.values = {.target = {.slot = slot, .field = j}}});
    }
  }

  void equations(std::size_t slot, const ADE& model) {
    const auto& fields = model.fields;
    if ((fields.empty() && model.couplings.empty()) || fields.size() != model.equations.size()) {
      throw std::invalid_argument("ADE requires one equation per auxiliary field");
    }
    std::vector<bool> defined(fields.size());
    for (const auto& eq : model.equations) {
      const auto evolution = normalize(eq);
      const auto target = find_field(fields, evolution.target);
      if (!target || defined[*target]) {
        throw std::invalid_argument("Invalid or duplicate auxiliary time derivative");
      }
      defined[*target] = true;
      auto& row = get({.slot = slot, .field = *target});
      row.mass = evolution.mass;
      for (const auto& t : evolution.rhs) append(row, t, slot);
    }
  }

  // A rate can be read only after its defining equation ran in this same RK stage.
  // Substitute completed sparse rows once so no stage needs to read partially written output.
  void expand(Row& row) {
    if (row.status == Row::Status::Complete) return;
    if (row.status == Row::Status::Visiting) {
      throw std::invalid_argument("Cyclic auxiliary rate dependency");
    }
    row.status = Row::Status::Visiting;
    for (const auto& rate : row.rates) {
      auto& source = get(rate.source);
      expand(source);
      for (const auto& term : source.values.terms) add(row.values.terms, multiply(term, rate));
    }
    row.status = Row::Status::Complete;
  }
};
}  // namespace

LocalCompiler::LocalCompiler(const Problem& problem, std::span<const std::size_t> ids)
    : m_primary(problem.equations()), m_models(ids.size()) {
  std::ranges::transform(ids, m_models.begin(),
                         [&](auto id) { return &problem.auxiliary()[id].model; });
}

std::vector<LocalOperation> LocalCompiler::compile(const Space::ElementGroup& group,
                                                   std::span<const std::size_t> rows,
                                                   const MaterialMap& materials) const {
  Assembly assembly{.primary = m_primary,
                    .models = m_models,
                    .samples = {.group = group, .rows = rows, .materials = materials}};
  assembly.declare(m_primary.fields());
  for (const auto& model : m_models) assembly.declare(model->fields);
  for (const auto& eq : m_primary.equations()) {
    const auto& time = eq.time_term();
    const auto index = m_primary.field_index(time.field);
    assembly.rows[index].mass = time.coefficient;
    for (const auto& t : eq.terms) {
      if (t.derivative == Derivative::Value) {
        assembly.append(assembly.rows[index], t, 0, -1.);
      }
    }
  }
  for (std::size_t i = 0; i < m_models.size(); ++i) assembly.equations(i + 1, *m_models[i]);
  // Establish every target mass before adding sources, regardless of registration order.
  for (std::size_t i = 0; i < m_models.size(); ++i) {
    for (const auto& coupling : m_models[i]->couplings) {
      auto& row = assembly.get(assembly.resolve(coupling.target, i + 1));
      for (const auto& term : coupling.contribution.terms()) assembly.append(row, term, i + 1);
    }
  }
  std::vector<LocalOperation> result;
  for (auto& row : assembly.rows) assembly.expand(row);
  for (auto& row : assembly.rows) {
    for (const auto& term : row.values.terms) {
      if (term.samples) {
        for (double value : *term.samples) checked(term.coefficient * value);
      }
    }
    if (row.values.target.slot || !row.values.terms.empty()) {
      result.push_back(std::move(row.values));
    }
  }
  return result;
}
}  // namespace oiseau::dg::solver::detail
