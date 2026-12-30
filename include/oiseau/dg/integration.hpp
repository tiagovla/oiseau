// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xtensor_forward.hpp>

#include "oiseau/dg/connectivity.hpp"
#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/quadrature_rule.hpp"
#include "oiseau/dg/space.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace oiseau::dg {
namespace detail {
class FaceRuleBuilder;
}

/**
 * @brief Precomputed volume and face integration operators for 1D, 2D, and 3D DG cells.
 * @details The rules follow the supplied Space cell groups and can be reused by
 * different equation systems on the same space. Rules own their data and can outlive
 * construction inputs. Rebuild after mesh edits. Cell references borrow this Integration.
 */
class Integration {
 public:
  /** @brief Array type for integration operators and quadrature data. */
  using Matrix = xt::xarray<double>;

  /** @brief Reference-cell volume operators shared by one cell shape and polynomial order. */
  struct ReferenceRule {
    /** @brief Reference mass matrix. */
    Matrix mass;
    /** @brief Inverse reference mass matrix. */
    Matrix inverse_mass;
    /** @brief Reference weak stiffness matrix in the @c r direction. */
    Matrix stiffness_r;
    /** @brief Reference weak stiffness matrix in the @c s direction. */
    Matrix stiffness_s;
    /** @brief Reference weak stiffness matrix in the @c t direction. */
    Matrix stiffness_t;
    /** @brief Inverse mass times reference stiffness in the @c r direction. */
    Matrix weak_derivative_r;
    /** @brief Inverse mass times reference stiffness in the @c s direction. */
    Matrix weak_derivative_s;
    /** @brief Inverse mass times reference stiffness in the @c t direction. */
    Matrix weak_derivative_t;
    /** @brief Strong nodal derivative matrix in the @c r direction. */
    Matrix derivative_r;
    /** @brief Strong nodal derivative matrix in the @c s direction. */
    Matrix derivative_s;
    /** @brief Strong nodal derivative matrix in the @c t direction. */
    Matrix derivative_t;
  };

  /**
   * @brief Weights and nodes on the canonical point, line, triangle, or square.
   * @details A point has a single unit weight and no local coordinates. For other shapes,
   * the rule integrates at least degree @f$2p+1@f$ exactly, per coordinate on the square.
   * Here @f$p@f$ is the higher of the adjacent cell orders on an interior face and
   * the local cell order on a boundary face. Curved and oblique patches can require higher orders.
   */
  using QuadratureRule = dg::QuadratureRule;

  /** @brief Face operators shared by cell shape, order, local face, quadrature, and orientation. */
  struct ReferenceFaceRule {
    /** @brief Canonical face quadrature used by the operators. */
    std::shared_ptr<const QuadratureRule> quadrature;
    /** @brief Trace interpolation matrix with shape [quadrature point, cell node]. */
    Matrix trace;
    /**
     * @brief Reference lift @f$M^{-1}T^TW@f$, stored as [quadrature point, test node].
     * @details @f$W@f$ uses canonical face weights. Physical scaling belongs to FaceRule.
     */
    Matrix lift;
    /// Quadrature points in parent cell coordinates, including orientation and patch mapping.
    Matrix points;
  };

  /** @brief Collocated face operators in the order of the face samples. */
  struct NodalFaceRule {
    /** @brief Volume node indices at the face samples. */
    std::vector<std::size_t> nodes;
    /** @brief Reference lift of the interpolated face flux, stored as [sample, test node]. */
    Matrix lift;
  };

  /** @brief Cell-specific volume operators for a variable Jacobian. */
  struct MappedVolume {
    Matrix mass;                       ///< Physical mass matrix.
    Matrix inverse_mass;               ///< Inverse physical mass matrix.
    std::array<Matrix, 3> stiffness;   ///< Stiffness matrices by physical axis.
    std::array<Matrix, 3> derivative;  ///< Differentiation matrices by physical axis.
  };

  /** @brief Integration data for one physical cell face or a portion of it. */
  struct FaceRule {
    /** @brief Parent face in the cell type's local order. */
    std::size_t local_face = 0;
    /** @brief Mesh index of the neighbor cell, or Connectivity::NO_NEIGHBOR on a boundary. */
    std::size_t neighbor_cell = Connectivity::NO_NEIGHBOR;
    /** @brief Interior reference face rule for the local cell. */
    std::shared_ptr<const ReferenceFaceRule> interior;
    /**
     * @brief Exterior reference face rule for the neighbor cell, or @c nullptr on a boundary.
     * @details On interior faces, both traces evaluate at the same physical points
     * in the same order. The exterior trace uses the neighbor's nodes.
     */
    std::shared_ptr<const ReferenceFaceRule> exterior;
    /** @brief Direct gathers and lift for matching cell types and orders, when nodes align. */
    std::shared_ptr<const NodalFaceRule> interior_nodal;
    /** @brief Neighbor gather at the interior nodal points, or nullptr on a boundary. */
    std::shared_ptr<const NodalFaceRule> exterior_nodal;

    /** @return Number of cached normals, one for an affine face or one per sample. */
    std::size_t normal_count() const { return m_surface ? m_surface->normals.size() : 1; }
    /** @return Outward unit normal at a quadrature point. */
    const std::array<double, 3>& normal(std::size_t q) const {
      return m_surface ? m_surface->normals[q] : m_outward_normal;
    }

    /** @return Number of quadrature points on the face. */
    std::size_t point_count() const { return interior->quadrature->weights.size(); }
    /** @brief Returns a quadrature weight scaled by the physical face measure ratio. */
    double physical_weight(std::size_t q) const {
      return m_surface ? m_surface->weights[q] : m_weight_scale * interior->quadrature->weights(q);
    }
    /** @brief Returns an entry of the physical lift for the local cell. */
    double physical_lift(std::size_t q, std::size_t node) const {
      return m_surface ? m_surface->lift(q, node) : m_lift_scale * interior->lift(q, node);
    }

    /** @return Scale for the collocated reference lift, if this face has nodal rules. */
    double nodal_lift_scale() const {
      if (!interior_nodal || m_surface) {
        throw std::logic_error("Nodal face lift scale is unavailable for this face");
      }
      return m_lift_scale;
    }

    /** @return True if the face has no neighbor cell. */
    bool is_boundary() const { return neighbor_cell == Connectivity::NO_NEIGHBOR; }

   private:
    friend class detail::FaceRuleBuilder;
    /** @brief Physical quadrature data for a non-affine face or a mortar. */
    struct SurfaceRule {
      std::vector<std::array<double, 3>> normals;
      std::vector<double> weights;
      Matrix lift;
    };

    /** @brief Physical samples when constant scaling is insufficient. */
    std::shared_ptr<const SurfaceRule> m_surface;
    /** @brief Outward unit normal for constant geometry. */
    std::array<double, 3> m_outward_normal{};
    /** @brief Ratio of physical face measure to canonical face measure. */
    double m_weight_scale = 0.0;
    /** @brief Face weight scale divided by @f$|\det J|@f$. */
    double m_lift_scale = 0.0;
  };

  /** @brief Volume and face integration data for one mesh cell. */
  struct CellRule {
    /** @brief Index of the Space group, or Connectivity::NO_NEIGHBOR for an inactive cell. */
    std::size_t group_index = Connectivity::NO_NEIGHBOR;
    /** @brief Index of this cell within its Space group. */
    std::size_t group_cell_index = 0;
    /** @brief Shared reference volume operators, or @c nullptr for an inactive cell. */
    std::shared_ptr<const ReferenceRule> reference;
    /** @brief Present for non-affine mappings. Scalar metrics below then refer to the center. */
    std::shared_ptr<const MappedVolume> mapped;
    /** @brief Absolute Jacobian determinant used to scale affine volume integrals. */
    double volume_jacobian = 0.0;
    /** @brief Padded row-major 3 by 3 inverse Jacobian @f$\partial(r,s,t)/\partial(x,y,z)@f$. */
    std::array<double, 9> inverse_jacobian{};

    /** @return True if the cell belongs to a Space element group. */
    bool has_group() const { return group_index != Connectivity::NO_NEIGHBOR; }
    /** @return Number of parent faces before subdivision into mortars. */
    std::size_t local_face_count() const {
      return m_face_rules.empty() ? 0 : m_face_rules.back().local_face + 1;
    }
    /** @return Flat face rules; split parent faces have one entry per mortar. */
    std::span<const FaceRule> face_rules() const { return m_face_rules; }
    /** @return Number of cell nodes, or zero for an inactive cell. */
    std::size_t node_count() const { return reference ? reference->mass.shape()[0] : 0; }
    /** @return Physical mass matrix, or an empty matrix for an inactive cell. */
    Matrix mass() const;
    /** @return Inverse physical mass matrix, or an empty matrix for an inactive cell. */
    Matrix inverse_mass() const;
    /**
     * @brief Returns the physical weak stiffness matrix in the x direction.
     * @details @f$S_x(i,j) = \int (\partial_x\phi_i)\phi_j = (D_x^TM)(i,j)@f$.
     * Rows are test nodes and columns are trial nodes. The y and z matrices follow
     * the same convention.
     * @return The stiffness matrix, or an empty matrix for an inactive cell.
     */
    Matrix stiffness_x() const;
    /** @return Physical y stiffness matrix, or an empty matrix if y is absent. */
    Matrix stiffness_y() const;
    /** @return Physical z stiffness matrix, or an empty matrix if z is absent. */
    Matrix stiffness_z() const;
    /** @brief Physical weak derivative @f$M^{-1}S_x@f$, stored as [test node, trial node]. */
    std::vector<double> weak_derivative_x;
    /** @brief Physical weak derivative @f$M^{-1}S_y@f$, stored as [test node, trial node]. */
    std::vector<double> weak_derivative_y;
    /** @brief Physical weak derivative @f$M^{-1}S_z@f$, stored as [test node, trial node]. */
    std::vector<double> weak_derivative_z;

   private:
    friend class detail::FaceRuleBuilder;
    /** @brief Flat face rules in parent-face order, with one entry per mortar patch. */
    std::vector<FaceRule> m_face_rules;
  };

  /**
   * @brief Builds integration rules for the cells in a DG space.
   * @param mesh Source mesh.
   * @param space DG cell groups and polynomial orders.
   * @param connectivity Face adjacency and orientation for the source mesh.
   * @param geometry Cell and face geometry for the source mesh.
   * @throws std::invalid_argument If the inputs refer to different meshes, a neighboring cell
   * is missing from the space, or a polynomial order is too large for face quadrature.
   */
  Integration(const mesh::Mesh& mesh, const Space& space, const Connectivity& connectivity,
              const Geometry& geometry);

  /**
   * @brief Builds integration rules for the cells in a DG space.
   * @param face_matching Search unmatched faces for geometric interfaces.
   * @param space Provides the mesh, DG cell groups and polynomial orders.
   * @throws std::invalid_argument If a neighboring cell is missing from the space or a
   * polynomial order is too large for face quadrature.
   */
  explicit Integration(const Space& space, FaceMatching face_matching = FaceMatching::VertexIds);

  /**
   * @return Rules in mesh cell order. Cells outside the Space have empty matrices.
   */
  std::span<const CellRule> cells() const { return m_cells; }
  /**
   * @brief Returns the integration rule for a mesh cell.
   * @param mesh_cell_index Index in the source mesh.
   * @return The cell rule, with empty matrices for a cell outside the Space.
   * @throws std::out_of_range If the mesh cell index is invalid.
   */
  const CellRule& cell(std::size_t mesh_cell_index) const;

 private:
  std::vector<CellRule> m_cells;
};

}  // namespace oiseau::dg
