# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

cmake_minimum_required(VERSION 3.29)

project(oiseau VERSION 0.1.0 LANGUAGES C CXX)

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(GNUInstallDirs)
include(Options)

add_subdirectory(vendor)

# ------------------------------------------------------------------------------
# Library Target
# ------------------------------------------------------------------------------

add_library(oiseau)
add_library(oiseau::oiseau ALIAS oiseau)
target_compile_features(oiseau PUBLIC cxx_std_23)
set_target_properties(oiseau PROPERTIES POSITION_INDEPENDENT_CODE ON)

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

set_property(
    SOURCE src/oiseau/utils/logging.cpp
    APPEND
    PROPERTY
        COMPILE_DEFINITIONS
            OISEAU_DEFAULT_LOG_LEVEL=SPDLOG_LEVEL_${OISEAU_LOG_LEVEL}
)
target_link_libraries(
    oiseau
    PRIVATE "$<BUILD_INTERFACE:xtensor_stack>"
    PUBLIC xtensor spdlog::spdlog
)
target_include_directories(
    oiseau
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
if(OISEAU_BUILD_PLOTTING)
    include(vendor/nanobind.cmake)
    add_library(oiseau-plotting)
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
        set_property(
            TARGET oiseau-plotting
            PROPERTY INSTALL_RPATH "@loader_path"
        )
    elseif(UNIX)
        set_property(TARGET oiseau-plotting PROPERTY INSTALL_RPATH "$ORIGIN")
    endif()
endif()

add_subdirectory(src)

# ------------------------------------------------------------------------------
# CMake modules
# ------------------------------------------------------------------------------

if(NOT OISEAU_BUILD_PYTHON_EXTENSION)
    include(Installation)
endif()

# ------------------------------------------------------------------------------
# Optional Subdirectories
# ------------------------------------------------------------------------------
if(OISEAU_SANITIZERS)
    include(Sanitizers)
endif()

if(OISEAU_BUILD_COVERAGE)
    include(Coverage)
endif()

if(OISEAU_BUILD_DEMO)
    add_subdirectory(demo)
endif()

if(OISEAU_BUILD_TEST)
    include(CTest)
    enable_testing()
    add_subdirectory(test)
endif()

if(OISEAU_BUILD_BENCHMARK)
    add_subdirectory(benchmark)
endif()

if(OISEAU_BUILD_DOCS)
    add_subdirectory(doc)
endif()

# ------------------------------------------------------------------------------
# Website
# ------------------------------------------------------------------------------
if(OISEAU_BUILD_DOCS AND OISEAU_BUILD_TEST)
    add_subdirectory(website)
endif()

include(OiseauBanner)
include(Summary)
