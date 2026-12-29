# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

configure_file(Doxyfile.in Doxyfile @ONLY)

add_custom_target(
    docs
    COMMAND Doxygen::doxygen Doxyfile
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    COMMENT "Generating API reference XML with Doxygen"
)
