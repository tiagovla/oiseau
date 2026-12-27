# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

add_library(oiseau-plotting pyplot.cpp tripcolor.cpp triplot.cpp)
add_library(oiseau::plotting ALIAS oiseau-plotting)
set_target_properties(
    oiseau-plotting
    PROPERTIES EXPORT_NAME plotting POSITION_INDEPENDENT_CODE ON
)
target_link_libraries(
    oiseau-plotting
    PUBLIC oiseau Python::Python ${OISEAU_NANOBIND_TARGET}
)
if(APPLE)
    set_property(TARGET oiseau-plotting PROPERTY INSTALL_RPATH "@loader_path")
elseif(UNIX)
    set_property(TARGET oiseau-plotting PROPERTY INSTALL_RPATH "$ORIGIN")
endif()
