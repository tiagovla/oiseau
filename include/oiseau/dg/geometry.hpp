// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "oiseau/mesh/cell.hpp"
#include "oiseau/mesh/mesh.hpp"

namespace oiseau::dg {

/**
 * @brief Stores geometric factors for top-dimensional cells in a mesh.
 * @details The mesh is referenced, not copied, and must outlive this object.
 * Geometry entries are indexed by source mesh cell. Lower-dimensional cells
 * have no entry.
 */
class Geometry {
  struct Builder;

 public:
  /** @brief Geometric data for one cell face. */
  struct FaceGeometry {
    /** @brief Outward unit normal at the reference face center, padded to three coordinates. */
    std::array<double, 3> outward_normal{};
    /**
     * @brief Physical face measure.
     * @details This is face length in 2D and face area in 3D. In 1D, it is 1.
     */
    double measure = 0.0;
    /**
     * @brief Ratio of physical to reference face measure.
     * @details For warped faces this is an average. Use Integration for pointwise weights.
     */
    double surface_jacobian = 0.0;
  };

  /** @brief Geometric data for one top-dimensional mesh cell.
   * @details The stored Jacobians and determinant describe the reference center for
   * non-affine mappings. Use evaluate() to obtain metrics elsewhere.
   */
  class CellGeometry {
   public:
    /** @brief Mapping data at a reference coordinate. */
    struct Evaluation {
      /** @brief Physical point, padded to three coordinates. */
      std::array<double, 3> point{};
      /** @brief Reference-to-physical Jacobian, padded row-major 3 by 3. */
      std::array<double, 9> jacobian{};
      /** @brief Physical-to-reference Jacobian, padded row-major 3 by 3. */
      std::array<double, 9> inverse_jacobian{};
      /** @brief Signed Jacobian determinant. */
      double determinant = 0.0;
    };

    /// Physical geometry at one face point.
    struct FaceSample {
      std::array<double, 3> point;   ///< Physical sample position.
      std::array<double, 3> normal;  ///< Outward unit normal.
      double measure;                ///< Surface Jacobian relative to the canonical patch.
    };

    /// Evaluate a face or mortar specified by its corners in cell reference coordinates.
    FaceSample face_sample(std::span<const std::array<double, 3>> vertices,
                           std::array<double, 2> uv) const;

    /** @brief Evaluates the cell mapping and its derivatives. */
    Evaluation evaluate(const std::array<double, 3>& reference) const;

    /** @brief Index of this cell in the source mesh. */
    std::size_t mesh_cell_index() const { return m_mesh_cell_index; }
    /// Return the reference cell shape.
    mesh::CellKind kind() const { return m_kind; }
    /// Geometry interpolation order, independent of the solution space.
    unsigned order() const { return m_order; }
    /** @brief Topological dimension of this cell. */
    std::size_t dimension() const { return m_dimension; }
    /// Return the reference-to-physical Jacobian at the cell center.
    const std::array<double, 9>& jacobian() const { return m_jacobian; }
    /// Return the physical-to-reference Jacobian at the cell center.
    const std::array<double, 9>& inverse_jacobian() const { return m_inverse_jacobian; }
    /** @brief Signed Jacobian determinant, centered for non-affine mappings. */
    double determinant() const { return m_determinant; }
    /// Whether the mapping has a constant Jacobian.
    bool is_affine() const { return m_is_affine; }
    /** @brief Face geometry in the cell type's local face order. */
    std::span<const FaceGeometry> faces() const { return m_faces; }

   private:
    friend class Geometry;
    friend struct Builder;
    CellGeometry() = default;
    std::array<double, 3> reference_center() const {
      if (m_kind == mesh::CellKind::Triangle) return {-1.0 / 3, -1.0 / 3, 0};
      if (m_kind == mesh::CellKind::Tetrahedron) return {-0.5, -0.5, -0.5};
      return {};
    }
    std::size_t m_mesh_cell_index = 0;
    mesh::CellKind m_kind = mesh::CellKind::Undefined;
    unsigned m_order = 1;
    std::size_t m_dimension = 0;
    std::array<double, 9> m_jacobian{};
    std::array<double, 9> m_inverse_jacobian{};
    double m_determinant = 0.0;
    bool m_is_affine = true;
    std::vector<FaceGeometry> m_faces;
    std::array<double, 3> m_reference_origin{};
    std::array<double, 3> m_physical_origin{};
    std::vector<std::array<double, 3>> m_geometry_nodes;
  };

  /**
   * @brief Computes geometric factors for the mesh's top-dimensional cells.
   * @param mesh Source mesh. It must outlive this object.
   * @throws std::invalid_argument If dimensions, coordinates, or cell geometry
   * are invalid, or if a cell mapping is folded or degenerate.
   * @throws std::out_of_range If a cell references a missing mesh vertex.
   */
  explicit Geometry(const mesh::Mesh& mesh);
  Geometry(const mesh::Mesh&&) = delete;

  /** @brief Returns the borrowed source mesh. Keep it alive and rebuild after mesh edits. */
  const mesh::Mesh& mesh() const { return m_mesh; }
  /**
   * @brief Checks whether geometric data exists for a mesh cell.
   * @param mesh_cell_index Source mesh cell index.
   * @return True if the cell is top-dimensional and has geometry data.
   */
  bool has_cell(std::size_t mesh_cell_index) const;
  /**
   * @brief Returns geometric data for a mesh cell.
   * @param mesh_cell_index Source mesh cell index.
   * @return The cell's geometric data.
   * @throws std::out_of_range If the index is invalid or the cell has no data.
   */
  const CellGeometry& cell(std::size_t mesh_cell_index) const;

 private:
  const mesh::Mesh& m_mesh;
  std::vector<std::optional<CellGeometry>> m_cells;
};

}  // namespace oiseau::dg
