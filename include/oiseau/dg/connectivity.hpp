// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <vector>

#include "oiseau/mesh/mesh.hpp"

namespace oiseau::dg {

class Geometry;

/** @brief Selects vertex identity or geometry for matching DG faces. */
enum class FaceMatching { VertexIds, Geometric };

/**
 * @brief Stores face adjacency for the top-dimensional cells of a 1D, 2D, or 3D mesh.
 * @details For exact matches, mesh topology supplies the neighbor indices. These faces also
 * store a vertex permutation so a numerical flux can align data from both
 * sides of the interface. Connections follow the cell type's local face order
 * and are indexed by the original mesh cell index.
 */
class Connectivity {
 public:
  /** @brief Sentinel for missing neighbor cell and face indices. */
  static constexpr std::size_t NO_NEIGHBOR = std::numeric_limits<std::size_t>::max();

  /** @brief Adjacency of one local face, including all its mortar patches. */
  struct FaceConnection {
    /**
     * @brief One shared integration domain with paired vertices in canonical face coordinates.
     * @details Use the first component on an edge. The second component is zero.
     * A triangle has reference corners (-1,-1), (1,-1), (-1,1). A square spans [-1,1]^2.
     */
    struct Mortar {
      std::size_t neighbor_cell = NO_NEIGHBOR;      ///< Adjacent cell index.
      std::size_t neighbor_face = NO_NEIGHBOR;      ///< Local face index on the adjacent cell.
      std::vector<std::array<double, 2>> interior;  ///< Patch vertices in local face coordinates.
      /// Matching vertices in neighbor face coordinates.
      std::vector<std::array<double, 2>> exterior;
    };

    /** @brief A whole face shared by vertex identity. */
    struct ExactMatch {
      std::size_t neighbor_cell = NO_NEIGHBOR;  ///< Adjacent cell index.
      std::size_t neighbor_face = NO_NEIGHBOR;  ///< Local face index on the adjacent cell.
      /** @brief Position of each local face vertex in the neighbor's face ordering. */
      std::vector<std::size_t> vertex_permutation;
    };

    /** @brief Present only for vertex matches. Geometric matches use mortars, even for one patch.
     */
    std::optional<ExactMatch> exact;
    /** @brief Geometric matches in place of a vertex permutation. Empty for exact matches. */
    std::vector<Mortar> mortars;

    /** @return True if this face has no neighboring cell or mortar. */
    bool is_boundary() const { return !exact && mortars.empty(); }
  };

  /**
   * @brief Calculates mesh adjacency and builds DG face connections.
   * @details Refreshes derived adjacency through
   * @c Topology::calculate_connectivity(). Rebuild after changing the mesh topology.
   * @param matching Geometric matching also couples unmatched edges and surfaces by position.
   * @param mesh Source mesh. It must outlive this object.
   * @throws std::invalid_argument If the mesh dimension is outside 1 through 3 or its connectivity
   * is invalid.
   * @throws std::out_of_range If adjacency references an invalid neighbor cell or face.
   * @throws std::runtime_error If the topology's adjacency counts differ from the cell's face
   * count.
   */
  explicit Connectivity(const mesh::Mesh& mesh, FaceMatching matching = FaceMatching::VertexIds);
  Connectivity(const mesh::Mesh&&, FaceMatching = FaceMatching::VertexIds) = delete;
  /// Reuse the existing cell mappings during geometric matching.
  Connectivity(const Geometry& geometry, FaceMatching matching);

  /** @return The borrowed source mesh. Keep it alive and rebuild after topology edits. */
  const mesh::Mesh& mesh() const { return m_mesh; }

  /**
   * @brief Returns the face connections for a mesh cell in local face order.
   * @param mesh_cell_index Index in the source mesh.
   * @return A view of the stored connections. Lower-dimensional cells return an empty span.
   * @throws std::out_of_range If the mesh cell index is invalid.
   */
  std::span<const FaceConnection> faces(std::size_t mesh_cell_index) const;

 private:
  Connectivity(const mesh::Mesh& mesh, FaceMatching matching, const Geometry* geometry);
  void match_geometric_faces(const Geometry& geometry);
  const mesh::Mesh& m_mesh;
  std::vector<std::vector<FaceConnection>> m_faces;
};

}  // namespace oiseau::dg
