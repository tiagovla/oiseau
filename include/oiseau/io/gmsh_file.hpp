// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <array>
#include <cstddef>
#include <istream>
#include <string>
#include <utility>
#include <vector>

namespace oiseau::io {

/// Gmsh file format header.
struct MeshFormatSection {
  double version{};         ///< Mesh format version.
  int is_binary{};          ///< Nonzero for binary encoding.
  std::size_t data_size{};  ///< Size of a size_t value in bytes.

  MeshFormatSection() = default;
  /// Record the version, encoding and data size.
  MeshFormatSection(double version, int is_binary, std::size_t data_size)
      : version(version), is_binary(is_binary), data_size(data_size) {}
};

/// One geometric entity and its group memberships.
struct EntityEntry {
  std::size_t tag;                      ///< Entity identifier within its dimension.
  std::vector<double> boundary_coords;  ///< Point coordinates or bounding box extrema.
  std::vector<int> physical_tags;       ///< Physical groups containing the entity.
  std::vector<int> bounding_tags;       ///< Signed tags of bounding entities.

  /// Record an entity with its oriented boundary.
  EntityEntry(std::size_t tag, std::vector<double>&& boundary_coords,
              std::vector<int>&& physical_tags, std::vector<int>&& bounding_tags)
      : tag(tag),
        boundary_coords(std::move(boundary_coords)),
        physical_tags(std::move(physical_tags)),
        bounding_tags(std::move(bounding_tags)) {}
  /// Record an entity without boundary tags.
  EntityEntry(std::size_t tag, std::vector<double>&& boundary_coords,
              std::vector<int>&& physical_tags)
      : tag(tag),
        boundary_coords(std::move(boundary_coords)),
        physical_tags(std::move(physical_tags)) {}
};

/// Geometric entities grouped by dimension.
struct EntitiesSection {
  /// Points, curves, surfaces and volumes in that order.
  std::array<std::vector<EntityEntry>, 4> blocks{};

  EntitiesSection() = default;
  /// Take ownership of the four entity lists.
  explicit EntitiesSection(std::array<std::vector<EntityEntry>, 4>&& blocks) : blocks(blocks) {}
};

/// Names assigned to physical groups.
struct PhysicalNamesSection {
  int num_physical_names{};          ///< Number of named groups.
  std::vector<int> dimensions{};     ///< Dimension of each group.
  std::vector<int> physical_tags{};  ///< Group identifiers within each dimension.
  std::vector<std::string> names{};  ///< Group labels in tag order.

  PhysicalNamesSection() = default;
  /// Associate group names with dimension and tag pairs.
  PhysicalNamesSection(int num_physical_names, std::vector<int>&& dimensions,
                       std::vector<int>&& physical_tags, std::vector<std::string>&& names)
      : num_physical_names(num_physical_names),
        dimensions(std::move(dimensions)),
        physical_tags(std::move(physical_tags)),
        names(std::move(names)) {};
};

/// Nodes classified on one geometric entity.
struct NodesBlock {
  int entity_dim;                      ///< Dimension of the owning entity.
  int entity_tag;                      ///< Tag of the owning entity.
  int parametric;                      ///< Nonzero when parametric coordinates are present.
  std::size_t num_nodes_in_block;      ///< Number of nodes in the block.
  std::vector<std::size_t> node_tags;  ///< Node identifiers in file order.
  std::vector<double> node_coords;     ///< Packed coordinates in node order.

  /// Group node tags and coordinates by entity.
  NodesBlock(int entity_dim, int entity_tag, int parametric, std::size_t num_nodes_in_block,
             std::vector<std::size_t>&& node_tags, std::vector<double>&& node_coords)
      : entity_dim(entity_dim),
        entity_tag(entity_tag),
        parametric(parametric),
        num_nodes_in_block(num_nodes_in_block),
        node_tags(std::move(node_tags)),
        node_coords(std::move(node_coords)) {}
};

/// Node blocks and their global tag range.
struct NodesSection {
  std::size_t num_entity_blocks{};   ///< Number of node blocks.
  std::size_t num_nodes{};           ///< Total node count.
  std::size_t min_node_tag{};        ///< Smallest node tag.
  std::size_t max_node_tag{};        ///< Largest node tag.
  std::vector<NodesBlock> blocks{};  ///< Node blocks in file order.

  NodesSection() = default;
  /// Collect node blocks with their section header.
  NodesSection(std::size_t num_entity_blocks, std::size_t num_nodes, std::size_t min_node_tag,
               std::size_t max_node_tag, std::vector<NodesBlock>&& blocks)
      : num_entity_blocks(num_entity_blocks),
        num_nodes(num_nodes),
        min_node_tag(min_node_tag),
        max_node_tag(max_node_tag),
        blocks(std::move(blocks)) {}
};

/// Elements of one type on a single entity.
struct ElementBlock {
  int entity_dim;                     ///< Dimension of the owning entity.
  int entity_tag;                     ///< Tag of the owning entity.
  int element_type;                   ///< Gmsh element type code.
  std::size_t num_elements_in_block;  ///< Number of elements in the block.
  std::vector<std::size_t> data;      ///< Element tags followed by their respective node tags.

  /// Store the connectivity records for one block.
  ElementBlock(int entity_dim, int entity_tag, int element_type, std::size_t num_elements_in_block,
               std::vector<std::size_t>&& data)
      : entity_dim(entity_dim),
        entity_tag(entity_tag),
        element_type(element_type),
        num_elements_in_block(num_elements_in_block),
        data(std::move(data)) {}
};

/// Element blocks and their global tag range.
struct ElementSection {
  std::size_t num_element_blocks{};    ///< Number of element blocks.
  std::size_t num_elements{};          ///< Total element count.
  std::size_t min_element_tag{};       ///< Smallest element tag.
  std::size_t max_element_tag{};       ///< Largest element tag.
  std::vector<ElementBlock> blocks{};  ///< Element blocks in file order.

  ElementSection() = default;
  /// Collect element blocks with their section header.
  ElementSection(std::size_t num_element_blocks, std::size_t num_elements,
                 std::size_t min_element_tag, std::size_t max_element_tag,
                 std::vector<ElementBlock>&& blocks)
      : num_element_blocks(num_element_blocks),
        num_elements(num_elements),
        min_element_tag(min_element_tag),
        max_element_tag(max_element_tag),
        blocks(std::move(blocks)) {}
};

/// Parsed sections of a Gmsh mesh file.
class GMSHFile {
 public:
  /// Assemble a mesh file from parsed sections.
  GMSHFile(MeshFormatSection&& mesh_format_section, PhysicalNamesSection&& physical_names_section,
           EntitiesSection&& entities_section, NodesSection&& nodes_section,
           ElementSection&& elements_section)
      : mesh_format_section(mesh_format_section),
        physical_names_section(std::move(physical_names_section)),
        entities_section(std::move(entities_section)),
        nodes_section(std::move(nodes_section)),
        elements_section(std::move(elements_section)) {}

  /// Read mesh sections from a stream.
  explicit GMSHFile(std::istream& f_handler) { read(f_handler); }

  MeshFormatSection mesh_format_section;        ///< Version and encoding.
  PhysicalNamesSection physical_names_section;  ///< Physical group labels.
  EntitiesSection entities_section;             ///< Geometric entities and their boundaries.
  NodesSection nodes_section;                   ///< Mesh node coordinates.
  ElementSection elements_section;              ///< Element connectivity.

 private:
  void read(std::istream& f_handler);
};

namespace detail {
/// Map a Lagrange element to its corner topology and geometry nodes.
struct LagrangeLayout {
  std::size_t linear_type{};             ///< Gmsh type code for the corresponding linear cell.
  std::vector<std::size_t> permutation;  ///< Gmsh node indices in geometry lattice order.
};
const LagrangeLayout* lagrange_layout(std::size_t type);

MeshFormatSection mesh_format_handler(std::istream& f_handler);
PhysicalNamesSection physical_names_handler(std::istream& f_handler);
EntitiesSection entities_handler(std::istream& f_handler, bool is_binary);
NodesSection nodes_handler(std::istream& f_handler, bool is_binary);
ElementSection elements_handler(std::istream& f_handler, bool is_binary);

}  // namespace detail
}  // namespace oiseau::io
