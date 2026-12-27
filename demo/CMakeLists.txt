# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin/demo")

set(demo_patterns "wave_propagation/*.cpp" "pec_cavity/*.cpp" "*.cpp")
file(GLOB demo_sources CONFIGURE_DEPENDS ${demo_patterns})
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${demo_sources})

foreach(source IN LISTS demo_sources)
    file(
        STRINGS "${source}"
        uses_plotting
        LIMIT_COUNT 1
        REGEX "^[ \t]*#[ \t]*include[ \t]*[<\"]oiseau/plotting/"
    )
    set(demo_library oiseau::oiseau)
    if(uses_plotting)
        if(NOT TARGET oiseau::plotting)
            continue()
        endif()
        set(demo_library oiseau::plotting)
    endif()

    get_filename_component(name "${source}" NAME_WE)
    add_executable(oiseau_${name} "${source}")
    target_link_libraries(oiseau_${name} PRIVATE ${demo_library} xtensor_stack)
endforeach()
