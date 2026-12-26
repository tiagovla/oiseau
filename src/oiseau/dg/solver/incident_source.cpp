// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/incident_source.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <ranges>
#include <stdexcept>

#include "oiseau/dg/solver/face_sampling.hpp"

namespace oiseau::dg::solver::detail {
namespace {

// Nodal gathers follow the solution nodes. Quadrature points must follow the
// geometry map even when its polynomial order exceeds the solution order.
std::vector<double> sample_points(const Space& space, std::size_t index,
                                  const Integration::CellRule& cell,
                                  const Integration::FaceRule& face, bool nodal) {
  const auto& mapping = space.geometry().cell(index);
  const auto dim = mapping.dimension();
  const FaceSampling sampling(face, nodal);
  if (sampling.interior_nodal) {
    const auto& nodes = space.element_groups()[cell.group_index].nodes;
    std::vector<double> points;
    points.reserve(sampling.count() * dim);
    for (const auto node : sampling.interior_nodal->nodes) {
      const auto* start = &nodes(cell.group_cell_index, node, 0);
      points.insert(points.end(), start, start + dim);
    }
    return points;
  }
  std::vector<double> points(sampling.count() * dim);
  for (std::size_t q = 0; q < sampling.count(); ++q) {
    std::array<double, 3> reference{};
    std::copy_n(face.interior->points.data() + q * dim, dim, reference.begin());
    const auto physical = mapping.evaluate(reference).point;
    std::copy_n(physical.begin(), dim, points.data() + q * dim);
  }
  return points;
}

}  // namespace

IncidentSource::IncidentSource(const Problem& problem, const Space& space,
                               const Integration& integration, const MaterialMap& materials,
                               bool nodal)
    : m_incident(problem.tfsf()->incident) {
  const auto& region = problem.tfsf()->region;
  const auto dim = static_cast<std::size_t>(space.mesh().topology().dimension());
  if (m_incident.dimension != 0 && m_incident.dimension != dim) {
    throw std::invalid_argument("TF/SF incident field dimension does not match the space");
  }
  m_incident.dimension = dim;
  if (m_incident.fields.empty() || !m_incident.evaluate) {
    throw std::invalid_argument("TF/SF requires incident fields and an evaluator");
  }
  if (!m_incident.background.empty() && m_incident.background.size() != m_incident.fields.size()) {
    throw std::invalid_argument("Expected a background coefficient for each incident field");
  }
  for (const auto& field : m_incident.fields) {
    const auto index = problem.equations().field_index(field);
    if (std::ranges::contains(m_indices, index)) {
      throw std::invalid_argument("Repeated TF/SF incident field");
    }
    m_indices.push_back(index);
  }

  const auto cells = integration.cells();
  std::vector<bool> total(cells.size());
  for (const auto index : region.cells()) {
    if (index >= cells.size() || !cells[index].has_group()) {
      throw std::invalid_argument("TF/SF cell is outside the DG space");
    }
    total[index] = true;
  }

  const auto parameters = problem.equations().time_parameters();
  for (std::size_t index = 0; index < cells.size(); ++index) {
    const auto& cell = cells[index];
    for (const auto& face : cell.face_rules()) {
      if (face.is_boundary()) {
        if (total[index]) throw std::invalid_argument("TF/SF region touches a physical boundary");
        continue;
      }
      const auto neighbor = face.neighbor_cell;
      if (total[index] == total[neighbor]) continue;

      for (const auto [i, field] : std::views::enumerate(m_indices)) {
        const auto& parameter = parameters[field];
        if (!parameter) continue;
        const double coefficient = materials.at(index)[*parameter];
        if (coefficient != materials.at(neighbor)[*parameter] ||
            (!m_incident.background.empty() && coefficient != m_incident.background[i])) {
          throw std::invalid_argument("Inconsistent TF/SF background material at interface");
        }
      }
      m_patches.emplace(&face, Patch{.sign = total[index] ? 1.0 : -1.0,
                                     .points = sample_points(space, index, cell, face, nodal)});
    }
  }
  if (m_patches.empty()) throw std::invalid_argument("TF/SF region has no interior interface");
}

void IncidentSource::correct(const Patch& patch, std::size_t sample, double time,
                             std::span<double> exterior, std::span<double> buffer) const {
  const auto dim = m_incident.dimension;
  const auto point = std::span(patch.points).subspan(sample * dim, dim);
  auto values = buffer.first(m_indices.size());
  std::ranges::fill(values, std::numeric_limits<double>::quiet_NaN());
  m_incident.evaluate(time, point, values);
  for (const auto [i, field] : std::views::enumerate(m_indices)) {
    if (!std::isfinite(values[i])) {
      throw std::invalid_argument("TF/SF incident field must supply finite values");
    }
    exterior[field] += patch.sign * values[i];
  }
}

}  // namespace oiseau::dg::solver::detail
