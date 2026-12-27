# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

include(GoogleTest)

if(TARGET oiseau_tfsf_1d)
    if(TARGET coverage)
        add_dependencies(coverage oiseau_tfsf_1d)
    endif()
    add_test(NAME test_tfsf.dielectric_reflection COMMAND oiseau_tfsf_1d)
endif()

include(macros.cmake)

add_subdirectory(dg)
add_subdirectory(io)
add_subdirectory(mesh)
add_subdirectory(time)
add_subdirectory(utils)
