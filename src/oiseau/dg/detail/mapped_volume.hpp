// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "oiseau/dg/geometry.hpp"
#include "oiseau/dg/integration.hpp"
#include "oiseau/dg/nodal/ref_element.hpp"

namespace oiseau::dg::detail {

Integration::MappedVolume make_mapped_volume(const Geometry::CellGeometry& geometry,
                                             const nodal::RefElement& element,
                                             const Integration::ReferenceRule& reference);

}  // namespace oiseau::dg::detail
