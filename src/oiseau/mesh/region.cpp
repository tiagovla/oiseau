// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include "oiseau/mesh/region.hpp"

#include <algorithm>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace oiseau::mesh {

Region::Region(std::size_t tag, std::string name, std::vector<std::size_t> cells)
    : m_tag(tag), m_name(std::move(name)) {
  add_cells(std::move(cells));
}

std::size_t Region::tag() const { return m_tag; }
const std::string& Region::name() const { return m_name; }

void Region::add_cells(std::vector<std::size_t> cell_indices) {
  if (m_cells.empty()) {
    m_cells = std::move(cell_indices);
  } else {
    // manylinux's libstdc++ lacks the C++23 append_range overload.
    m_cells.insert(m_cells.end(), cell_indices.begin(), cell_indices.end());
  }
  std::ranges::sort(m_cells);
  const auto [unique_end, end] = std::ranges::unique(m_cells);
  m_cells.erase(unique_end, end);
}

const std::vector<std::size_t>& Region::cells() const { return m_cells; }

Region Region::operator&(const Region& other) const {
  Region result(0, m_name + " & " + other.m_name, {});
  std::ranges::set_intersection(m_cells, other.m_cells, std::back_inserter(result.m_cells));
  return result;
}

Region Region::operator-(const Region& other) const {
  Region result(0, m_name + " - " + other.m_name, {});
  std::ranges::set_difference(m_cells, other.m_cells, std::back_inserter(result.m_cells));
  return result;
}

Region Region::operator|(const Region& other) const {
  if (m_tag != other.m_tag || m_name != other.m_name) {
    throw std::invalid_argument("Regions must have the same tag and name to merge");
  }

  Region merged(m_tag, m_name, {});
  std::ranges::set_union(m_cells, other.m_cells, std::back_inserter(merged.m_cells));
  return merged;
}

}  // namespace oiseau::mesh
