# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

find_program(NODE_EXECUTABLE node REQUIRED)
add_test(
    NAME wasm.cavity
    COMMAND
        "${NODE_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/cavity.mjs"
        "${PROJECT_BINARY_DIR}/oiseau.mjs"
)
