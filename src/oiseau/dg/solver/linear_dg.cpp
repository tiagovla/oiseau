// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/dg/solver/linear_dg.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#include <xtensor/generators/xbuilder.hpp>

#include "oiseau/dg/equation.hpp"
#include "oiseau/dg/field.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/solver/face_sampling.hpp"
#include "oiseau/dg/solver/group_operators.hpp"
#include "oiseau/dg/solver/incident_source.hpp"
#include "oiseau/dg/solver/linear_flux.hpp"
#include "oiseau/dg/solver/local/local_operators.hpp"
#include "oiseau/dg/solver/material_map.hpp"
#include "oiseau/dg/solver/state_layout.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/mesh.hpp"
#include "oiseau/mesh/topology.hpp"

namespace oiseau::dg::solver {
using detail::FaceSampling;
using detail::FaceScratch;
using detail::NodalValues;
using detail::PackedCell;

/// Reusable storage for residual assembly.
template <std::size_t Dimension>
struct LinearDG<Dimension>::Workspace::Data {
  /// Operators for the solver dimension.
  using GroupOperators = detail::GroupOperators<Dimension>;
  /// Dense buffer for grouped fluxes.
  using Matrix = typename GroupOperators::Matrix;

  /// Bind the group operators and set the buffer reuse policy.
  Data(std::span<const GroupOperators> groups, std::size_t fields, bool retain)
      : scratch(fields), groups(groups), buffers(groups.size()), retain(retain) {}

  /// Allocate the group buffer on demand and view one cell.
  PackedCell packed_cell(const Integration::CellRule& cell, std::size_t count) {
    const auto& group = groups[cell.group_index];
    const auto fields = scratch.interior_trace.size();
    auto& buffer = buffers[cell.group_index];
    if (!buffer) {
      // Unused nodal columns on quadrature faces must contribute zero. The sampling
      // pattern is fixed for this solver, so those columns are never overwritten.
      buffer.emplace(xt::zeros<double>({count * fields, group.stride()}));
    }
    return group.packed_cell(*buffer, cell.group_cell_index, fields);
  }

  /// Apply group operators and release temporary storage if requested.
  void apply_group(std::size_t index, xt::xarray<double>& derivative) {
    auto& buffer = buffers[index];
    groups[index].apply(*buffer, derivative, result);
    if (!retain) buffer.reset();
  }

  /// Shared matrix product output.
  Matrix result;        // Groups finish sequentially and share one BLAS output buffer.
  FaceScratch scratch;  ///< Temporary traces and fluxes for one sample.
  std::span<const GroupOperators> groups;      ///< Operators borrowed from the solver.
  std::vector<std::optional<Matrix>> buffers;  ///< Lazily allocated flux buffer for each group.
  bool retain;                                 ///< Keep buffers between residual evaluations.
};

/// Compiled data and assembly routines for one solver.
template <std::size_t Dimension>
struct LinearDG<Dimension>::Impl {
  /// Shared operators for each element group.
  using GroupOperators = detail::GroupOperators<Dimension>;
  /// Flux evaluator bound to the solver policies.
  using LinearFlux = detail::LinearFlux<Dimension, Policies>;
  /// State indexing and initial condition sampling.
  using StateLayout = detail::StateLayout<Dimension, InitialCondition>;

  std::unique_ptr<Space> owned_space;  ///< Space built by the mesh constructor, if any.
  const Space* space = nullptr;        ///< Active space, either owned or borrowed.
  Integration integration;             ///< Volume and face integration rules.
  EquationSystem equations;            ///< Governing linear equations.
  detail::MaterialMap materials;       ///< Material lookup by mesh cell.
  detail::LocalOperators local;        ///< Cell-local source and auxiliary operators.
  StateLayout layout;                  ///< Primary and auxiliary storage layout.
  Policies policies;                   ///< Numerical flux and boundary callbacks.

  LinearFlux linear_flux;                          ///< Compiled volume and face fluxes.
  std::optional<detail::IncidentSource> incident;  ///< Optional incident wave correction.
  /// Differentiation and lifting operators by group.
  std::vector<GroupOperators> group_operators;

  /// Build the mesh integration rules and cache the flux operators shared by all time steps.
  Impl(std::unique_ptr<Space> owned, const Space* input_space, const Problem& problem,
       Policies input_policies)
      : owned_space(std::move(owned)),
        space(owned_space ? owned_space.get() : input_space),
        integration(check_space_dimension(*space), input_policies.face_matching),
        equations(problem.equations()),
        materials(problem, integration),
        local(problem, integration, *space, materials),
        layout(*space, equations, local.blocks()),
        policies(std::move(input_policies)),
        linear_flux(equations, integration, policies, materials) {
    if (problem.boundary_state()) {
      if (policies.boundary_state) throw std::invalid_argument("Duplicate boundary state");
      policies.boundary_state = problem.boundary_state();
    }
    if (problem.tfsf()) {
      incident.emplace(problem, *space, integration, materials,
                       policies.face_integration == FaceIntegration::Nodal);
    }
    const auto groups = space->element_groups();
    group_operators.reserve(groups.size());
    std::ranges::transform(groups, std::back_inserter(group_operators), [this](const auto& group) {
      return GroupOperators(group, integration, policies.face_integration == FaceIntegration::Nodal,
                            materials);
    });
  }

  // Check both borrowed and owned spaces before building connectivity.
  /// Require the space dimension to match the solver.
  static const Space& check_space_dimension(const Space& space) {
    if (space.mesh().topology().dimension() != static_cast<int>(Dimension)) {
      throw std::invalid_argument("LinearDG mesh dimension must match the solver dimension");
    }
    return space;
  }

  /// Pack one row per cell and equation, with one block of trial nodes per reference axis.
  void pack_volume_flux(const Integration::CellRule& cell, NodalValues values, std::size_t fields,
                        const PackedCell& packed) const {
    // The affine inverse Jacobian is constant, so transform the flux before differentiating.
    for (std::size_t trial = 0; trial < values.node_count; ++trial) {
      for (std::size_t equation = 0; equation < fields; ++equation) {
        const auto flux = linear_flux.reference_flux_at_node(values.data + trial * fields, fields,
                                                             equation, cell.inverse_jacobian);
        for (std::size_t reference_axis = 0; reference_axis < Dimension; ++reference_axis) {
          packed.volume(equation, reference_axis, trial) = flux[reference_axis];
        }
      }
    }
  }

  // Mapped cells already include inverse physical mass in their differentiation matrices.
  /// Accumulate the volume contribution for a variable Jacobian.
  void add_mapped_volume(const Integration::MappedVolume& volume, NodalValues values,
                         std::size_t fields, std::span<double> derivative) const {
    for (std::size_t trial = 0; trial < values.node_count; ++trial) {
      for (std::size_t equation = 0; equation < fields; ++equation) {
        const auto flux =
            linear_flux.physical_flux_at_node(values.data + trial * fields, fields, equation);
        for (std::size_t axis = 0; axis < Dimension; ++axis) {
          for (std::size_t test = 0; test < values.node_count; ++test) {
            derivative[test * fields + equation] -=
                volume.derivative[axis](test, trial) * flux[axis];
          }
        }
      }
    }
  }

  // A collocated sample already has all fields contiguous in the input state.
  /// View all field values at one node.
  static std::span<const double> nodal_trace(NodalValues values, std::size_t volume_node,
                                             std::size_t fields) {
    return {values.data + volume_node * fields, fields};
  }

  /// Evaluate all fields at a face sample using the volume basis functions.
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

  /// Read the neighbor trace or evaluate the boundary callback.
  std::span<const double> sample_exterior_trace(const Integration::FaceRule& face,
                                                const Integration::NodalFaceRule* nodal,
                                                NodalValues neighbor, std::size_t sample,
                                                std::span<const double> interior,
                                                const Normal& normal,
                                                std::vector<double>& trace) const {
    if (nodal) return nodal_trace(neighbor, nodal->nodes[sample], interior.size());
    if (!face.is_boundary()) {
      return interpolate_trace(trace, face.exterior->trace, sample, neighbor);
    }
    if (!policies.boundary_state) return interior;

    std::ranges::copy(interior, trace.begin());
    policies.boundary_state(interior, normal, trace);
    return trace;
  }

  /// Paired traces at one face sample.
  struct FaceTraces {
    std::span<const double> interior;  ///< Trace on the local side.
    std::span<const double> exterior;  ///< Trace across the face.
  };

  /// Evaluate both traces at the same physical point.
  FaceTraces sample_traces(const FaceSampling& sampling, std::size_t sample, const Normal& normal,
                           NodalValues cell, NodalValues neighbor, FaceScratch& scratch) const {
    const auto* nodal = sampling.interior_nodal;
    const auto interior =
        nodal ? nodal_trace(cell, nodal->nodes[sample], scratch.interior_trace.size())
              : interpolate_trace(scratch.interior_trace, sampling.face.interior->trace, sample,
                                  cell);
    const auto exterior = sample_exterior_trace(sampling.face, sampling.exterior_nodal, neighbor,
                                                sample, interior, normal, scratch.exterior_trace);
    return {interior, exterior};
  }

  /// Correct the exterior trace at an incident interface.
  void apply_incident_field(const detail::IncidentSource::Patch& patch, std::size_t sample,
                            double time, FaceTraces& traces, FaceScratch& scratch) const {
    // A nodal gather aliases the neighbor's state. Quadrature already uses scratch.
    if (traces.exterior.data() != scratch.exterior_trace.data()) {
      std::ranges::copy(traces.exterior, scratch.exterior_trace.begin());
      traces.exterior = scratch.exterior_trace;
    }
    // The flux operator fills exterior_normal_flux after both traces are ready.
    incident->correct(patch, sample, time, scratch.exterior_trace, scratch.exterior_normal_flux);
  }

  /// Pack nodal corrections for the group lift and apply quadrature corrections directly.
  static void accumulate_face_correction(const FaceSampling& sampling, std::size_t sample,
                                         std::span<const double> correction,
                                         double nodal_lift_scale, const PackedCell& packed,
                                         std::span<const std::size_t> columns,
                                         std::span<double> derivative) {
    if (!sampling.interior_nodal) {
      GroupOperators::apply_quadrature_lift(sampling.face, sample, correction, packed.node_count,
                                            derivative);
      return;
    }
    const auto column = columns[sampling.interior_nodal->nodes[sample]];
    for (std::size_t equation = 0; equation < correction.size(); ++equation) {
      packed.face(equation, column) = nodal_lift_scale * correction[equation];
    }
  }

  /// Accumulate the contribution of one face patch.
  void add_face_derivative(double time, const Integration::FaceRule& face,
                           std::span<const typename LinearFlux::FaceFluxOperators> fluxes,
                           NodalValues cell, NodalValues neighbor, std::span<double> derivative,
                           FaceScratch& scratch, const PackedCell& packed,
                           std::span<const std::size_t> columns) const {
    const FaceSampling sampling(face, policies.face_integration == FaceIntegration::Nodal);
    const auto sample_count = sampling.count();
    const auto* patch = incident ? incident->find_patch(face) : nullptr;
    const auto nodal_lift_scale = sampling.interior_nodal ? face.nodal_lift_scale() : 0.0;

    for (std::size_t sample = 0; sample < sample_count; ++sample) {
      const auto& operators = fluxes[fluxes.size() == 1 ? 0 : sample];
      auto traces = sample_traces(sampling, sample, operators.normal, cell, neighbor, scratch);
      if (patch) apply_incident_field(*patch, sample, time, traces, scratch);
      linear_flux.set_face_flux_correction(operators, traces.interior, traces.exterior, scratch);
      accumulate_face_correction(sampling, sample, scratch.correction, nodal_lift_scale, packed,
                                 columns, derivative);
    }
  }

  /// Process all face patches of one cell.
  void assemble_faces(double time, std::size_t cell_index, const Integration::CellRule& cell,
                      const State& state, NodalValues values, std::span<double> derivative,
                      const PackedCell& packed, FaceScratch& scratch) const {
    const auto& group = group_operators[cell.group_index];
    const auto fields = scratch.interior_trace.size();
    auto fluxes = linear_flux.face_operators(cell_index);
    for (const auto& face : cell.face_rules()) {
      const auto neighbor =
          face.is_boundary()
              ? values
              : StateLayout::nodal_values(state, integration.cell(face.neighbor_cell), fields);
      add_face_derivative(time, face, fluxes.first(face.normal_count()), values, neighbor,
                          derivative, scratch, packed, group.face_columns(face.local_face));
      fluxes = fluxes.subspan(face.normal_count());
    }
  }

  /// Assemble the time derivative without advancing time. Keep callbacks in mesh order.
  /// Only interleaved groups need simultaneous buffers for a single evaluation.
  void assemble(double time, const State& state, State& output,
                typename Workspace::Data& workspace) const {
    // GroupOperators applies the symbolic time factors to the complete primary residual.
    local.apply(state, output);
    const auto fields = equations.fields().size();
    for (const auto [cell_index, cell] : std::views::enumerate(integration.cells())) {
      if (!cell.has_group()) continue;

      auto& group_derivative = output.groups[cell.group_index];
      const auto group_cell_count = group_derivative.shape()[0];
      const auto values = StateLayout::nodal_values(state, cell, fields);
      const auto derivative = StateLayout::cell_derivative(output, cell, fields);
      const auto packed = workspace.packed_cell(cell, group_cell_count);

      if (cell.mapped) {
        add_mapped_volume(*cell.mapped, values, fields, derivative);
      } else {
        pack_volume_flux(cell, values, fields, packed);
      }
      assemble_faces(time, cell_index, cell, state, values, derivative, packed, workspace.scratch);

      const bool group_complete = cell.group_cell_index + 1 == group_cell_count;
      if (group_complete) {
        workspace.apply_group(cell.group_index, group_derivative);
      }
    }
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
               Policies{.flux = std::move(numerical_flux),
                        .boundary_state = std::move(boundary_state),
                        .face_integration = face_integration}) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(const Space& space, EquationSystem equations, WaveSpeed wave_speed,
                              BoundaryState boundary_state, FaceIntegration face_integration)
    : LinearDG(space, std::move(equations), rusanov(std::move(wave_speed)),
               std::move(boundary_state), face_integration) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(const Space& space, EquationSystem equations,
                              NumericalFlux numerical_flux, BoundaryState boundary_state,
                              FaceIntegration face_integration)
    : LinearDG(space, std::move(equations),
               Policies{.flux = std::move(numerical_flux),
                        .boundary_state = std::move(boundary_state),
                        .face_integration = face_integration}) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders,
                              EquationSystem equations, Policies policies)
    : LinearDG(mesh, orders, Problem(std::move(equations)), std::move(policies)) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(mesh::Mesh& mesh, const std::vector<unsigned>& orders,
                              const Problem& problem, Policies policies)
    : m_impl(std::make_unique<Impl>(std::make_unique<Space>(mesh, orders), nullptr, problem,
                                    std::move(policies))) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(const Space& space, EquationSystem equations, Policies policies)
    : LinearDG(space, Problem(std::move(equations)), std::move(policies)) {}

template <std::size_t Dimension>
LinearDG<Dimension>::LinearDG(const Space& space, const Problem& problem, Policies policies)
    : m_impl(std::make_unique<Impl>(nullptr, &space, problem, std::move(policies))) {}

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

template <std::size_t Dimension>
std::span<const AuxiliaryBlock> LinearDG<Dimension>::auxiliary_blocks() const {
  return m_impl->local.blocks();
}

// Average the normal fluxes and subtract half the wave-speed bound times the state jump.
template <std::size_t Dimension>
auto LinearDG<Dimension>::rusanov(WaveSpeed wave_speed) -> NumericalFlux {
  if (!wave_speed) throw std::invalid_argument("Rusanov flux requires a wave-speed bound");
  return [wave_speed = std::move(wave_speed)](const FaceSample& face, std::span<double> flux) {
    if (flux.size() != face.interior_trace.size() || flux.size() != face.exterior_trace.size() ||
        flux.size() != face.interior_normal_flux.size() ||
        flux.size() != face.exterior_normal_flux.size()) {
      throw std::invalid_argument("Rusanov flux state and physical flux sizes must match");
    }
    const auto speed = wave_speed(face.normal());
    if (!std::isfinite(speed) || speed < 0.0) {
      throw std::invalid_argument("Rusanov wave-speed bound must be finite and nonnegative");
    }
    for (std::size_t field = 0; field < flux.size(); ++field) {
      flux[field] = face.average_flux(field) - 0.5 * speed * face.jump(field);
    }
  };
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::zero_state() const -> State {
  return m_impl->layout.zero_state();
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::initial_state(const Field& field, const InitialCondition& value) const
    -> State {
  return m_impl->layout.initial_state(field, value);
}

template <std::size_t Dimension>
void LinearDG<Dimension>::set_initial_condition(State& state, const Field& field,
                                                const InitialCondition& value) const {
  m_impl->layout.set_initial_condition(state, field, value);
}

template <std::size_t Dimension>
LinearDG<Dimension>::Workspace::Workspace(std::unique_ptr<Data> data) : m_data(std::move(data)) {}

template <std::size_t Dimension>
LinearDG<Dimension>::Workspace::Workspace(Workspace&&) noexcept = default;

template <std::size_t Dimension>
auto LinearDG<Dimension>::Workspace::operator=(Workspace&&) noexcept -> Workspace& = default;

template <std::size_t Dimension>
LinearDG<Dimension>::Workspace::~Workspace() = default;

template <std::size_t Dimension>
auto LinearDG<Dimension>::make_workspace() const -> Workspace {
  return Workspace(std::make_unique<typename Workspace::Data>(m_impl->group_operators,
                                                              equations().fields().size(), true));
}

template <std::size_t Dimension>
void LinearDG<Dimension>::rhs(const State& input, State& output, Workspace& workspace) const {
  if (m_impl->incident) throw std::logic_error("TF/SF sources require an explicit RHS time");
  rhs(0.0, input, output, workspace);
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::rhs(const State& state) const -> State {
  if (m_impl->incident) throw std::logic_error("TF/SF sources require an explicit RHS time");
  return rhs(0.0, state);
}

template <std::size_t Dimension>
void LinearDG<Dimension>::rhs(double time, const State& input, State& output,
                              Workspace& workspace) const {
  if (!std::isfinite(time)) throw std::invalid_argument("RHS time must be finite");
  if (&input == &output) throw std::invalid_argument("RHS input and output must be distinct");
  if (!workspace.m_data || workspace.m_data->groups.data() != m_impl->group_operators.data()) {
    throw std::invalid_argument("RHS workspace belongs to a different solver");
  }
  m_impl->layout.validate(input);
  m_impl->layout.validate(output);
  for (auto& group : output.groups) group.fill(0.0);
  m_impl->assemble(time, input, output, *workspace.m_data);
}

template <std::size_t Dimension>
auto LinearDG<Dimension>::rhs(double time, const State& state) const -> State {
  if (!std::isfinite(time)) throw std::invalid_argument("RHS time must be finite");
  m_impl->layout.validate(state);
  auto output = zero_state();
  typename Workspace::Data workspace(m_impl->group_operators, equations().fields().size(), false);
  m_impl->assemble(time, state, output, workspace);
  return output;
}

template class LinearDG<1>;
template class LinearDG<2>;
template class LinearDG<3>;

}  // namespace oiseau::dg::solver
