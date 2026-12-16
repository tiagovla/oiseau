// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <vector>
#include <xtensor-blas/xblas.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/containers/xtensor.hpp>
#include <xtensor/core/xtensor_forward.hpp>

#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/solver/detail/material_map.hpp"
#include "oiseau/dg/space.hpp"

namespace oiseau::dg::solver::detail {

// View of one cell's equation rows in the group's BLAS input matrix.
struct PackedCell {
  double* data;
  std::size_t stride;
  std::size_t node_count;

  double& volume(std::size_t equation, std::size_t axis, std::size_t node) const {
    return data[equation * stride + axis * node_count + node];
  }

  double& face(std::size_t equation, std::size_t column) const {
    return data[equation * stride + column];
  }
};

template <std::size_t Dimension>
class GroupOperators {
 public:
  using Matrix = xt::xtensor<double, 2>;

  // Stack the transposed differentiation matrices and nodal lifts shared by each group.
  GroupOperators(const Space::ElementGroup& group, const Integration& integration,
                 bool collocate_faces, const MaterialMap& materials)
      : m_cells(group.cell_indices), m_materials(materials) {
    const auto& first = integration.cell(group.cell_indices.front());
    const auto nodes = first.node_count();
    const auto faces = group_nodal_faces(group, integration, first.faces.size(), collocate_faces);
    auto samples = Dimension * nodes;
    m_face_columns.resize(faces.size());
    for (std::size_t f = 0; f < faces.size(); ++f) {
      if (!faces[f]) continue;
      auto& columns = m_face_columns[f];
      columns.resize(nodes);
      // Rotated faces can enumerate the same volume nodes in different sample orders.
      for (const auto node : faces[f]->nodes) columns[node] = samples++;
    }

    m_matrix = Matrix::from_shape({samples, nodes});
    fill_derivative_rows(m_matrix, *first.reference);
    auto* lift = m_matrix.data() + Dimension * nodes * nodes;
    for (const auto* face : faces) {
      if (face) lift = std::copy_n(face->lift.data(), face->lift.size(), lift);
    }
  }

  std::size_t stride() const { return m_matrix.shape()[0]; }

  PackedCell packed_cell(Matrix& buffer, std::size_t cell, std::size_t fields) const {
    return {buffer.data() + cell * fields * stride(), stride(), m_matrix.shape()[1]};
  }

  std::span<const std::size_t> face_columns(std::size_t face) const { return m_face_columns[face]; }

  // Differentiate each reference flux component along its axis and sum at the test node.
  // Strong form: du/dt = -div(F) - lift(F* - dot(F_interior, n)).
  void apply(const Matrix& packed, xt::xarray<double>& derivative, Matrix& result) const {
    const auto nodes = derivative.shape()[1];
    const auto fields = derivative.shape()[2];
    result.resize({packed.shape()[0], nodes});
    xt::blas::gemm(packed, m_matrix, result, false, false, -1.0);
    // Accumulate into [cell, node, field] to preserve any direct quadrature contributions.
    for (std::size_t cell = 0; cell < derivative.shape()[0]; ++cell) {
      const auto inverse = m_materials.inverse(m_cells[cell]);
      auto* out = derivative.data() + cell * nodes * fields;
      const auto* in = result.data() + cell * fields * nodes;
      for (std::size_t node = 0; node < nodes; ++node) {
        for (std::size_t field = 0; field < fields; ++field) {
          auto& value = out[node * fields + field];
          value += in[field * nodes + node];
          // Scale the complete residual, including any quadrature face lifts.
          if (!inverse.empty()) value *= inverse[field];
        }
      }
    }
  }

  static void apply_quadrature_lift(const Integration::FaceRule& face, std::size_t sample,
                                    std::span<const double> correction, std::size_t node_count,
                                    std::span<double> derivative) {
    const auto fields = correction.size();
    const auto* lift = face.interior->lift.data() + sample * node_count;
    for (std::size_t test = 0; test < node_count; ++test) {
      for (std::size_t equation = 0; equation < fields; ++equation) {
        derivative[test * fields + equation] -= face.lift_scale * lift[test] * correction[equation];
      }
    }
  }

 private:
  static std::vector<const Integration::NodalFaceRule*> group_nodal_faces(
      const Space::ElementGroup& group, const Integration& integration, std::size_t face_count,
      bool collocate_faces) {
    std::vector<const Integration::NodalFaceRule*> faces(face_count, nullptr);
    if (!collocate_faces) return faces;

    // A mixed-order interface can require quadrature on only some cells of the group.
    for (const auto index : group.cell_indices) {
      const auto& cell = integration.cell(index);
      for (std::size_t f = 0; f < face_count; ++f) {
        if (!faces[f]) faces[f] = cell.faces[f].interior_nodal.get();
      }
    }
    return faces;
  }

  static void fill_derivative_rows(Matrix& matrix, const Integration::ReferenceRule& reference) {
    const auto nodes = matrix.shape()[1];
    const std::array derivatives = {&reference.derivative_r, &reference.derivative_s,
                                    &reference.derivative_t};
    for (std::size_t axis = 0; axis < Dimension; ++axis) {
      for (std::size_t trial = 0; trial < nodes; ++trial) {
        for (std::size_t test = 0; test < nodes; ++test) {
          matrix(axis * nodes + trial, test) = (*derivatives[axis])(test, trial);
        }
      }
    }
  }

  std::span<const std::size_t> m_cells;
  const MaterialMap& m_materials;
  Matrix m_matrix;                                       // [volume or face sample, test node]
  std::vector<std::vector<std::size_t>> m_face_columns;  // [local face][volume node]
};

}  // namespace oiseau::dg::solver::detail
