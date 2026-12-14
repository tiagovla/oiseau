// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/linear_dg.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#include <xtensor-blas/xblas.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"
#include "oiseau/utils/logging.hpp"

namespace oiseau::dg::solver {
template <std::size_t Dimension>
struct LinearDG<Dimension>::Impl {
  struct FaceFluxOperators {
    Normal normal{};
    std::vector<double> normal_flux_matrix;  // [equation, field]
  };

  struct CellFluxOperators {
    std::vector<FaceFluxOperators> faces;
  };

  struct NodalValues {
    const double* data;
    std::size_t node_count;
  };

  struct FaceScratch {
    // Allocate per-field buffers once for reuse across all face samples.
    explicit FaceScratch(std::size_t fields)
        : interior_trace(fields),
          exterior_trace(fields),
          interior_normal_flux(fields),
          exterior_normal_flux(fields),
          correction(fields) {}

    std::vector<double> interior_trace;
    std::vector<double> exterior_trace;
    std::vector<double> interior_normal_flux;
    std::vector<double> exterior_normal_flux;
    std::vector<double> correction;
  };

  struct GroupOperators {
    Integration::Matrix matrix;                          // [volume or face sample, test node]
    std::vector<std::vector<std::size_t>> face_columns;  // [local face][volume node]
  };

  std::shared_ptr<Space> owned_space;
  const Space* space = nullptr;
  Connectivity connectivity;
  Geometry geometry;
  Integration integration;
  EquationSystem equations;
  NumericalFlux numerical_flux;
  InPlaceFlux flux_into;
  BoundaryState boundary_state;
  FaceIntegration face_integration;
  std::array<std::vector<std::vector<double>>, Dimension> flux_matrices;
  std::vector<CellFluxOperators> normal_flux_operators;
  std::vector<GroupOperators> group_operators;

  // Build the mesh integration rules and cache the flux operators shared by all time steps.
  Impl(mesh::Mesh& mesh, std::shared_ptr<Space> owned, const Space* input_space,
       EquationSystem input_equations, Policies policies)
      : owned_space(std::move(owned)),
        space(owned_space ? owned_space.get() : input_space),
        connectivity(check_mesh_dimension(mesh)),
        geometry(mesh),
        integration(mesh, *space, connectivity, geometry),
        equations(std::move(input_equations)),
        numerical_flux(std::move(policies.numerical_flux)),
        flux_into(std::move(policies.flux_into)),
        boundary_state(std::move(policies.boundary_state)),
        face_integration(policies.collocate_faces ? FaceIntegration::Nodal
                                                  : FaceIntegration::Quadrature) {
    validate_solver_inputs();
    initialize_flux_matrices();
    initialize_normal_flux_operators();
    initialize_group_operators();
  }

  // Reject incompatible meshes before constructing the space or connectivity.
  static mesh::Mesh& check_mesh_dimension(mesh::Mesh& mesh) {
    if (mesh.topology().dimension() != static_cast<int>(Dimension)) {
      throw std::invalid_argument("LinearDG mesh dimension must match the solver dimension");
    }
    return mesh;
  }

  // Require one flux policy and reject nonzero derivatives along missing axes.
  void validate_solver_inputs() const {
    if (static_cast<bool>(numerical_flux) == static_cast<bool>(flux_into)) {
      throw std::invalid_argument("LinearDG requires exactly one numerical flux policy");
    }

    if constexpr (Dimension < 3) {
      if (std::ranges::any_of(equations.equations(), [](const Equation& equation) {
            return std::ranges::any_of(equation.terms, [](const LinearTerm& term) {
              const auto unsupported = term.derivative == Derivative::Z ||
                                       (Dimension == 1 && term.derivative == Derivative::Y);
              return unsupported && term.coefficient != 0.0;
            });
          })) {
        throw std::invalid_argument("Equation derivative exceeds the LinearDG mesh dimension");
      }
    }
  }

  // Build one matrix per physical axis mapping field values to fluxes in equation order.
  void initialize_flux_matrices() {
    const auto fields = equations.fields();
    LOG_DEBUG("Assembling {}D linear DG flux matrices for {} fields", Dimension, fields.size());
    for (auto& matrix : flux_matrices) {
      matrix.assign(fields.size(), std::vector<double>(fields.size(), 0.0));
    }
    constexpr std::array directions = {Derivative::X, Derivative::Y, Derivative::Z};
    for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
      for (std::size_t equation = 0; equation < fields.size(); ++equation) {
        for (std::size_t field = 0; field < fields.size(); ++field) {
          flux_matrices[physical_axis][equation][field] = equations.flux_coefficient(
              fields[equation], directions[physical_axis], fields[field]);
        }
      }
    }
  }

  // Project the directional flux matrices onto the outward normal of this face.
  void initialize_normal_flux_matrix(FaceFluxOperators& face, std::size_t fields) const {
    face.normal_flux_matrix.resize(fields * fields);
    for (std::size_t equation = 0; equation < fields; ++equation) {
      for (std::size_t field = 0; field < fields; ++field) {
        for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
          face.normal_flux_matrix[equation * fields + field] +=
              face.normal[physical_axis] * flux_matrices[physical_axis][equation][field];
        }
      }
    }
  }

  // Cache normals and flux matrices in the same cell and face order as the integration rules.
  void initialize_normal_flux_operators() {
    const auto fields = equations.fields().size();
    LOG_DEBUG("Precomputing DG normal flux operators");
    normal_flux_operators.reserve(integration.cells().size());
    for (const auto& cell_rule : integration.cells()) {
      auto& cell = normal_flux_operators.emplace_back();
      if (!cell_rule.has_group()) continue;

      cell.faces.reserve(cell_rule.faces.size());
      for (const auto& face_rule : cell_rule.faces) {
        auto& face = cell.faces.emplace_back();
        std::copy_n(face_rule.outward_normal.begin(), Dimension, face.normal.begin());
        initialize_normal_flux_matrix(face, fields);
      }
    }
  }

  std::vector<const Integration::NodalFaceRule*> group_nodal_faces(const Space::ElementGroup& group,
                                                                   std::size_t face_count) const {
    std::vector<const Integration::NodalFaceRule*> faces(face_count, nullptr);
    if (face_integration == FaceIntegration::Quadrature) return faces;

    // A mixed-order interface can require quadrature on only some cells of the group.
    for (const auto index : group.cell_indices) {
      const auto& cell = integration.cell(index);
      for (std::size_t f = 0; f < face_count; ++f) {
        if (!faces[f]) faces[f] = cell.faces[f].interior_nodal.get();
      }
    }
    return faces;
  }

  static void fill_derivative_rows(Integration::Matrix& matrix,
                                   const Integration::ReferenceRule& reference) {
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

  // Stack the transposed differentiation matrices and nodal lifts shared by each group.
  void initialize_group_operators() {
    for (const auto& group : space->element_groups()) {
      const auto& first = integration.cell(group.cell_indices.front());
      const auto nodes = first.node_count();
      auto& operators = group_operators.emplace_back();
      const auto faces = group_nodal_faces(group, first.faces.size());
      auto samples = Dimension * nodes;
      operators.face_columns.resize(faces.size());
      for (std::size_t f = 0; f < faces.size(); ++f) {
        if (!faces[f]) continue;
        auto& columns = operators.face_columns[f];
        columns.resize(nodes);
        // Rotated faces can enumerate the same volume nodes in different sample orders.
        for (const auto node : faces[f]->nodes) columns[node] = samples++;
      }

      operators.matrix = Integration::Matrix::from_shape({samples, nodes});
      fill_derivative_rows(operators.matrix, *first.reference);
      auto* lift = operators.matrix.data() + Dimension * nodes * nodes;
      for (const auto* face : faces) {
        if (face) lift = std::copy_n(face->lift.data(), face->lift.size(), lift);
      }
    }
  }

  // Check row-major strides for direct indexing. Singleton axes can have arbitrary strides.
  static void validate_state_strides(const xt::xarray<double>& values) {
    const auto& shape = values.shape();
    const auto& strides = values.strides();
    const auto wrong_field_stride = shape[2] > 1 && strides[2] != 1;
    const auto wrong_node_stride = shape[1] > 1 && std::cmp_not_equal(strides[1], shape[2]);
    const auto wrong_cell_stride =
        shape[0] > 1 && std::cmp_not_equal(strides[0], shape[1] * shape[2]);
    if (wrong_field_stride || wrong_node_stride || wrong_cell_stride) {
      throw std::invalid_argument("State arrays must use contiguous row-major storage");
    }
  }

  // Check that each group matches the space and stores every field at each node.
  void validate_state(const State& state) const {
    const auto groups = space->element_groups();
    if (state.groups.size() != groups.size()) {
      throw std::invalid_argument("State group count does not match Space");
    }
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
      const auto& values = state.groups[group_index];
      const auto& nodes = groups[group_index].nodes;
      if (values.dimension() != 3 || values.shape()[0] != nodes.shape()[0] ||
          values.shape()[1] != nodes.shape()[1] || values.shape()[2] != equations.fields().size()) {
        throw std::invalid_argument(
            "State arrays must have shape [group cells, group nodes, number of fields]");
      }
      validate_state_strides(values);
    }
  }

  // Allocate a zero-filled [cell, node, field] array for each element group.
  State zero_state() const {
    State state;
    const auto fields = equations.fields().size();
    const auto groups = space->element_groups();
    state.groups.reserve(groups.size());
    for (const auto& group : groups) {
      const auto& shape = group.nodes.shape();
      const std::array<std::size_t, 3> state_shape = {shape[0], shape[1], fields};
      state.groups.emplace_back(xt::zeros<double>(state_shape));
    }
    return state;
  }

  // Pass the physical coordinates of one node to the dimension-specific callback.
  static double sample_initial_condition(const InitialCondition& value,
                                         const xt::xarray<double>& nodes, std::size_t cell,
                                         std::size_t node) {
    if constexpr (Dimension == 1) {
      return value(nodes(cell, node, 0));
    } else if constexpr (Dimension == 2) {
      return value(nodes(cell, node, 0), nodes(cell, node, 1));
    } else {
      return value(nodes(cell, node, 0), nodes(cell, node, 1), nodes(cell, node, 2));
    }
  }

  // Overwrite one field at every node while preserving the other fields.
  void set_initial_condition(State& state, const Field& field,
                             const InitialCondition& value) const {
    if (!value) throw std::invalid_argument("Initial condition callback cannot be empty");
    validate_state(state);
    const auto field_index = equations.field_index(field);
    const auto groups = space->element_groups();
    LOG_DEBUG("Sampling initial condition for DG field {} across {} groups", field_index,
              groups.size());
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
      const auto& nodes = groups[group_index].nodes;
      for (std::size_t cell = 0; cell < nodes.shape()[0]; ++cell) {
        for (std::size_t node = 0; node < nodes.shape()[1]; ++node) {
          state.groups[group_index](cell, node, field_index) =
              sample_initial_condition(value, nodes, cell, node);
        }
      }
    }
  }

  // Initialize the requested field and leave all other fields zero.
  State initial_state(const Field& field, const InitialCondition& value) const {
    auto state = zero_state();
    set_initial_condition(state, field, value);
    return state;
  }

  // Locate the first field of the first node in this cell without copying the state.
  static NodalValues nodal_values(const State& state, const Integration::CellRule& cell,
                                  std::size_t fields) {
    const auto& group = state.groups[cell.group_index];
    const auto node_count = group.shape()[1];
    return {group.data() + cell.group_cell_index * node_count * fields, node_count};
  }

  // Compute the physical flux for one equation and map it to reference coordinates.
  std::array<double, Dimension> reference_flux_at_node(
      const double* node_values, std::size_t fields, std::size_t equation,
      const std::array<double, 9>& inverse_jacobian) const {
    std::array<double, Dimension> physical_flux{};
    for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
      for (std::size_t field = 0; field < fields; ++field) {
        physical_flux[physical_axis] +=
            flux_matrices[physical_axis][equation][field] * node_values[field];
      }
    }
    std::array<double, Dimension> reference_flux{};
    for (std::size_t reference_axis = 0; reference_axis < Dimension; ++reference_axis) {
      for (std::size_t physical_axis = 0; physical_axis < Dimension; ++physical_axis) {
        reference_flux[reference_axis] +=
            inverse_jacobian[reference_axis * 3 + physical_axis] * physical_flux[physical_axis];
      }
    }
    return reference_flux;
  }

  // Pack one row per cell and equation, with one block of trial nodes per reference axis.
  void pack_volume_flux(const Integration::CellRule& cell, NodalValues values, std::size_t fields,
                        double* packed, std::size_t stride) const {
    const auto node_count = values.node_count;
    // The affine inverse Jacobian is constant, so transform the flux before differentiating.
    for (std::size_t trial = 0; trial < node_count; ++trial) {
      for (std::size_t equation = 0; equation < fields; ++equation) {
        const auto flux = reference_flux_at_node(values.data + trial * fields, fields, equation,
                                                 cell.inverse_jacobian);
        for (std::size_t reference_axis = 0; reference_axis < Dimension; ++reference_axis) {
          packed[equation * stride + reference_axis * node_count + trial] = flux[reference_axis];
        }
      }
    }
  }

  // A collocated sample already has all fields contiguous in the input state.
  static std::span<const double> nodal_trace(NodalValues values, std::size_t volume_node,
                                             std::size_t fields) {
    return {values.data + volume_node * fields, fields};
  }

  // Evaluate all fields at a face sample using the volume basis functions.
  static std::span<const double> interpolate_trace(std::vector<double>& trace,
                                                   const Integration::Matrix& trace_basis,
                                                   std::size_t sample, NodalValues values) {
    const auto fields = trace.size();
    const auto* basis = trace_basis.data() + sample * values.node_count;
    std::ranges::fill(trace, 0.0);
    for (std::size_t node = 0; node < values.node_count; ++node) {
      for (std::size_t field = 0; field < fields; ++field) {
        trace[field] += basis[node] * values.data[node * fields + field];
      }
    }
    return trace;
  }

  std::span<const double> sample_exterior_trace(const Integration::FaceRule& face,
                                                const Integration::NodalFaceRule* nodal,
                                                NodalValues neighbor, std::size_t sample,
                                                std::span<const double> interior,
                                                const Normal& normal,
                                                std::vector<double>& trace) const {
    if (nodal) return nodal_trace(neighbor, nodal->nodes[sample], interior.size());
    if (!face.is_boundary())
      return interpolate_trace(trace, face.exterior->trace, sample, neighbor);
    if (!boundary_state) return interior;

    std::ranges::copy(interior, trace.begin());
    boundary_state(interior, normal, trace);
    return trace;
  }

  // Use the local outward normal for both traces, then subtract the interior normal flux from
  // the numerical flux.
  void set_face_flux_correction(const FaceFluxOperators& operators,
                                std::span<const double> interior_trace,
                                std::span<const double> exterior_trace,
                                FaceScratch& scratch) const {
    const auto fields = interior_trace.size();
    for (std::size_t equation = 0; equation < fields; ++equation) {
      const auto* normal_matrix = operators.normal_flux_matrix.data() + equation * fields;
      double interior_flux = 0.0;
      double exterior_flux = 0.0;
      for (std::size_t field = 0; field < fields; ++field) {
        interior_flux += normal_matrix[field] * interior_trace[field];
        exterior_flux += normal_matrix[field] * exterior_trace[field];
      }
      scratch.interior_normal_flux[equation] = interior_flux;
      scratch.exterior_normal_flux[equation] = exterior_flux;
    }
    if (flux_into) {
      flux_into(interior_trace, exterior_trace, operators.normal, scratch.interior_normal_flux,
                scratch.exterior_normal_flux, scratch.correction);
    } else {
      scratch.correction =
          numerical_flux(interior_trace, exterior_trace, operators.normal,
                         scratch.interior_normal_flux, scratch.exterior_normal_flux);
    }
    if (scratch.correction.size() != fields) {
      throw std::invalid_argument("Numerical flux must return one value per equation field");
    }
    for (std::size_t equation = 0; equation < fields; ++equation) {
      scratch.correction[equation] -= scratch.interior_normal_flux[equation];
    }
  }

  static void apply_quadrature_lift(const Integration::FaceRule& face, std::size_t sample,
                                    std::span<const double> correction, std::size_t node_count,
                                    double* derivative) {
    const auto fields = correction.size();
    const auto* lift = face.interior->lift.data() + sample * node_count;
    for (std::size_t test = 0; test < node_count; ++test) {
      for (std::size_t equation = 0; equation < fields; ++equation) {
        derivative[test * fields + equation] -= face.lift_scale * lift[test] * correction[equation];
      }
    }
  }

  // Pack nodal corrections for the group lift and apply quadrature corrections directly.
  void add_face_derivative(const Integration::FaceRule& face, const FaceFluxOperators& operators,
                           NodalValues cell, NodalValues neighbor, double* derivative,
                           FaceScratch& scratch, double* packed, std::size_t stride,
                           std::span<const std::size_t> columns) const {
    const auto fields = scratch.interior_trace.size();
    const auto node_count = cell.node_count;
    const auto* interior_nodal =
        face_integration == FaceIntegration::Nodal ? face.interior_nodal.get() : nullptr;
    const auto* exterior_nodal = interior_nodal ? face.exterior_nodal.get() : nullptr;
    const auto sample_count = interior_nodal ? interior_nodal->nodes.size() : face.point_count();
    for (std::size_t sample = 0; sample < sample_count; ++sample) {
      const auto interior =
          interior_nodal
              ? nodal_trace(cell, interior_nodal->nodes[sample], fields)
              : interpolate_trace(scratch.interior_trace, face.interior->trace, sample, cell);
      const auto exterior = sample_exterior_trace(face, exterior_nodal, neighbor, sample, interior,
                                                  operators.normal, scratch.exterior_trace);

      set_face_flux_correction(operators, interior, exterior, scratch);
      if (interior_nodal) {
        const auto column = columns[interior_nodal->nodes[sample]];
        for (std::size_t equation = 0; equation < fields; ++equation) {
          packed[equation * stride + column] = face.lift_scale * scratch.correction[equation];
        }
        continue;
      }
      apply_quadrature_lift(face, sample, scratch.correction, node_count, derivative);
    }
  }

  // Differentiate each reference flux component along its axis and sum at the test node.
  // Strong form: du/dt = -div(F) - lift(F* - dot(F_interior, n)).
  static void apply_group_operators(const Integration::Matrix& packed,
                                    const Integration::Matrix& matrix,
                                    Integration::Matrix& derivative) {
    const auto nodes = derivative.shape()[1];
    const auto fields = derivative.shape()[2];
    auto result = Integration::Matrix::from_shape({packed.shape()[0], nodes});
    xt::blas::gemm(packed, matrix, result, false, false, -1.0);
    // Accumulate into [cell, node, field] to preserve any direct quadrature contributions.
    for (std::size_t cell = 0; cell < derivative.shape()[0]; ++cell) {
      auto* out = derivative.data() + cell * nodes * fields;
      const auto* in = result.data() + cell * fields * nodes;
      for (std::size_t node = 0; node < nodes; ++node) {
        for (std::size_t field = 0; field < fields; ++field) {
          out[node * fields + field] += in[field * nodes + node];
        }
      }
    }
  }

  // Assemble the time derivative from volume and face contributions without advancing time.
  State rhs(const State& state) const {
    validate_state(state);
    auto output = zero_state();
    const auto fields = equations.fields().size();
    FaceScratch scratch(fields);
    // Keep callbacks in mesh order. Only interleaved groups need simultaneous buffers.
    std::vector<std::optional<Integration::Matrix>> buffers(group_operators.size());

    const auto cell_rules = integration.cells();
    for (std::size_t cell_index = 0; cell_index < cell_rules.size(); ++cell_index) {
      const auto& cell = cell_rules[cell_index];
      if (!cell.has_group()) continue;
      const auto values = nodal_values(state, cell, fields);
      auto& derivative = output.groups[cell.group_index];
      const auto& group = group_operators[cell.group_index];
      const auto stride = group.matrix.shape()[0];
      auto& buffer = buffers[cell.group_index];
      if (!buffer) {
        // Unused nodal columns on quadrature faces must contribute zero.
        buffer.emplace(xt::zeros<double>({derivative.shape()[0] * fields, stride}));
      }
      auto* packed = buffer->data() + cell.group_cell_index * fields * stride;
      auto* out = derivative.data() + cell.group_cell_index * values.node_count * fields;
      pack_volume_flux(cell, values, fields, packed, stride);

      const auto& operators = normal_flux_operators[cell_index];
      for (std::size_t face_index = 0; face_index < cell.faces.size(); ++face_index) {
        const auto& face = cell.faces[face_index];
        const auto& neighbor = face.is_boundary() ? cell : integration.cell(face.neighbor_cell);
        add_face_derivative(face, operators.faces[face_index], values,
                            nodal_values(state, neighbor, fields), out, scratch, packed, stride,
                            group.face_columns[face_index]);
      }
      if (cell.group_cell_index + 1 == derivative.shape()[0]) {
        apply_group_operators(*buffer, group.matrix, derivative);
        buffer.reset();
      }
    }
    return output;
  }
};

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders,
                              EquationSystem equations, WaveSpeed wave_speed,
                              BoundaryState boundary_state, FaceIntegration face_integration)
    : LinearDG(mesh, orders, std::move(equations), rusanov(std::move(wave_speed)),
               std::move(boundary_state), face_integration) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders,
                              EquationSystem equations, NumericalFlux numerical_flux,
                              BoundaryState boundary_state, FaceIntegration face_integration)
    : LinearDG(mesh, orders, std::move(equations),
               Policies{.numerical_flux = std::move(numerical_flux),
                        .boundary_state = std::move(boundary_state),
                        .collocate_faces = face_integration == FaceIntegration::Nodal}) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations,
                              WaveSpeed wave_speed, BoundaryState boundary_state,
                              FaceIntegration face_integration)
    : LinearDG(mesh, space, std::move(equations), rusanov(std::move(wave_speed)),
               std::move(boundary_state), face_integration) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations,
                              NumericalFlux numerical_flux, BoundaryState boundary_state,
                              FaceIntegration face_integration)
    : LinearDG(mesh, space, std::move(equations),
               Policies{.numerical_flux = std::move(numerical_flux),
                        .boundary_state = std::move(boundary_state),
                        .collocate_faces = face_integration == FaceIntegration::Nodal}) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders,
                              EquationSystem equations, Policies policies)
    : m_impl(std::make_unique<Impl>(
          mesh, std::make_shared<Space>(Impl::check_mesh_dimension(mesh), orders), nullptr,
          std::move(equations), std::move(policies))) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const Space& space, EquationSystem equations,
                              Policies policies)
    : m_impl(std::make_unique<Impl>(mesh, nullptr, &space, std::move(equations),
                                    std::move(policies))) {}

template <std::size_t Dimension>
LinearDG<Dimension>::~LinearDG() = default;

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(LinearDG&&) noexcept = default;

template <std::size_t Dimension>
LinearDG<Dimension>& LinearDG<Dimension>::operator=(LinearDG&&) noexcept = default;

template <std::size_t Dimension>
const Space& LinearDG<Dimension>::space() const {
  return *m_impl->space;
}

template <std::size_t Dimension>
const EquationSystem& LinearDG<Dimension>::equations() const {
  return m_impl->equations;
}

// Average the normal fluxes and subtract half the wave-speed bound times the state jump.
template <std::size_t Dimension>
auto LinearDG<Dimension>::rusanov(WaveSpeed wave_speed) -> NumericalFlux {
  if (!wave_speed) throw std::invalid_argument("Rusanov flux requires a wave-speed bound");
  return [wave_speed = std::move(wave_speed)](
             std::span<const double> interior_trace, std::span<const double> exterior_trace,
             const Normal& normal, std::span<const double> interior_normal_flux,
             std::span<const double> exterior_normal_flux) {
    if (interior_trace.size() != exterior_trace.size() ||
        interior_trace.size() != interior_normal_flux.size() ||
        interior_trace.size() != exterior_normal_flux.size()) {
      throw std::invalid_argument("Rusanov flux state and physical flux sizes must match");
    }
    const auto speed = wave_speed(normal);
    if (!std::isfinite(speed) || speed < 0.0) {
      throw std::invalid_argument("Rusanov wave-speed bound must be finite and nonnegative");
    }
    std::vector<double> flux(interior_trace.size());
    for (std::size_t field = 0; field < flux.size(); ++field) {
      flux[field] = 0.5 * (interior_normal_flux[field] + exterior_normal_flux[field]) -
                    0.5 * speed * (exterior_trace[field] - interior_trace[field]);
    }
    return flux;
  };
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::zero_state() const -> State {
  return m_impl->zero_state();
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::initial_state(const Field& field, const InitialCondition& value) const
    -> State {
  return m_impl->initial_state(field, value);
}

template <std::size_t Dimension>
void LinearDG<Dimension>::set_initial_condition(State& state, const Field& field,
                                                const InitialCondition& value) const {
  m_impl->set_initial_condition(state, field, value);
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::rhs(const State& state) const -> State {
  return m_impl->rhs(state);
}

template class LinearDG<1>;
template class LinearDG<2>;
template class LinearDG<3>;

}  // namespace oiseau::dg::solver
