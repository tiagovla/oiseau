// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstddef>
#include <functional>
#include <span>
#include <vector>

#include "oiseau/dg/field.hpp"

namespace oiseau::dg {

/// Known incident solution in the background medium. Write one value per field
/// in declaration order at the given stage time and physical point. The spans
/// are borrowed only for the call. Unlisted primary fields receive no incident wave.
struct IncidentField {
  std::vector<Field> fields;  ///< Field order used by the incident wave callback.
  /// Write incident values at the requested time and position.
  std::function<void(double time, std::span<const double> point, std::span<double> values)>
      evaluate;
  /// Zero accepts any space dimension.
  std::size_t dimension = 0;
  /// Optional expected time coefficients of the background equations, in fields order.
  std::vector<double> background{};
};

/// Store total fields in the selected cells and scattered fields elsewhere.
/// The interface must lie on interior face patches in a uniform background.
struct TFSF {
  IncidentField incident;  ///< Known background solution across the interface.
};

}  // namespace oiseau::dg
