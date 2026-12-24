// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>

#include "oiseau/dg/integration.hpp"

namespace oiseau::dg::solver::detail {

// Flux traces and TF/SF source points must fall back to quadrature on the same faces.
struct FaceSampling {
  FaceSampling(const Integration::FaceRule& face, bool nodal)
      : face(face),
        interior_nodal(nodal ? face.interior_nodal.get() : nullptr),
        exterior_nodal(interior_nodal ? face.exterior_nodal.get() : nullptr) {}

  std::size_t count() const {
    return interior_nodal ? interior_nodal->nodes.size() : face.point_count();
  }

  const Integration::FaceRule& face;
  const Integration::NodalFaceRule* interior_nodal;
  const Integration::NodalFaceRule* exterior_nodal;
};

}  // namespace oiseau::dg::solver::detail
