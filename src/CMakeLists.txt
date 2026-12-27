# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

# Keep library artifacts at the project build root unless the caller overrides it.
foreach(kind IN ITEMS ARCHIVE LIBRARY RUNTIME)
    if(NOT DEFINED CMAKE_${kind}_OUTPUT_DIRECTORY)
        set(CMAKE_${kind}_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
    endif()
endforeach()

add_library(oiseau)
add_library(oiseau::oiseau ALIAS oiseau)
target_compile_features(oiseau PUBLIC cxx_std_23)
set_target_properties(oiseau PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_link_libraries(
    oiseau
    PRIVATE "$<BUILD_INTERFACE:xtensor_stack>"
    PUBLIC xtensor spdlog::spdlog
)
target_include_directories(
    oiseau
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_sources(
    oiseau
    PRIVATE
        oiseau/dg/connectivity/connectivity.cpp
        oiseau/dg/connectivity/mortar.cpp
        oiseau/dg/geometry/geometry.cpp
        oiseau/dg/integration/integration.cpp
        oiseau/dg/integration/mapped_volume.cpp
        oiseau/dg/integration/quadrature.cpp
        oiseau/dg/nodal/ref_element.cpp
        oiseau/dg/nodal/ref_hexahedron.cpp
        oiseau/dg/nodal/ref_line.cpp
        oiseau/dg/nodal/ref_quadrilateral.cpp
        oiseau/dg/nodal/ref_tetrahedron.cpp
        oiseau/dg/nodal/ref_triangle.cpp
        oiseau/dg/physics/dispersion.cpp
        oiseau/dg/physics/plane_wave.cpp
        oiseau/dg/physics/pml.cpp
        oiseau/dg/solver/incident_source.cpp
        oiseau/dg/solver/linear_dg.cpp
        oiseau/dg/solver/local/auxiliary_layout.cpp
        oiseau/dg/solver/local/local_compiler.cpp
        oiseau/dg/solver/local/local_operators.cpp
        oiseau/dg/space.cpp
        oiseau/io/gmsh.cpp
        oiseau/io/gmsh_file.cpp
        oiseau/mesh/cell.cpp
        oiseau/mesh/geometry.cpp
        oiseau/mesh/mesh.cpp
        oiseau/mesh/region.cpp
        oiseau/mesh/topology.cpp
        oiseau/utils/integration.cpp
        oiseau/utils/logging.cpp
)

set_property(
    SOURCE oiseau/utils/logging.cpp
    APPEND
    PROPERTY
        COMPILE_DEFINITIONS
            OISEAU_DEFAULT_LOG_LEVEL=SPDLOG_LEVEL_${OISEAU_LOG_LEVEL}
)

if(OISEAU_PRECOMPILE_HEADERS)
    target_precompile_headers(
        oiseau
        PRIVATE
            <algorithm>
            <array>
            <cmath>
            <cstddef>
            <cstdint>
            <limits>
            <memory>
            <span>
            <stdexcept>
            <string>
            <string_view>
            <utility>
            <vector>
            <xtensor-blas/xlinalg.hpp>
            <xtensor/containers/xarray.hpp>
            <xtensor/containers/xtensor.hpp>
            <xtensor/core/xtensor_forward.hpp>
            <xtensor/generators/xbuilder.hpp>
            <xtensor/misc/xmanipulation.hpp>
            <xtensor/views/xslice.hpp>
            <xtensor/views/xview.hpp>
    )
endif()

if(OISEAU_BUILD_PLOTTING)
    add_subdirectory(oiseau/plotting)
endif()
