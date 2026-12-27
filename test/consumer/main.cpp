// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#include <oiseau/utils/integration.hpp>
#include <oiseau/utils/logging.hpp>

int main(int argc, char** argv) {
  oiseau::logging::init(argc, argv);
  const auto nodes = oiseau::utils::integration::jacobi_gl(4, 0.0, 0.0);
  return nodes.size() == 5 ? 0 : 1;
}
