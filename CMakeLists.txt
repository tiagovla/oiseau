# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

cmake_minimum_required(VERSION 3.29)

project(oiseau VERSION 0.1.0 LANGUAGES C CXX)

# ------------------------------------------------------------------------------
# Build Configuration
# ------------------------------------------------------------------------------

# Enable compile commands for tools like clangd
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Require modern C++ standard
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default to Debug build if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE
        "Debug"
        CACHE STRING
        "Choose the type of build: Debug, Release, RelWithDebInfo, MinSizeRel."
        FORCE
    )
endif()

# ------------------------------------------------------------------------------
# Build Options
# ------------------------------------------------------------------------------

option(
    OISEAU_SANITIZERS
    "Enable AddressSanitizer and UndefinedBehaviorSanitizer"
    OFF
)
option(OISEAU_BUILD_PLOTTING "Build Python-backed C++ plotting support" ON)
option(OISEAU_BUILD_DEMO "Build demo applications" ON)
option(OISEAU_BUILD_TEST "Build unit tests" ON)
option(OISEAU_BUILD_DOCS "Build documentation" OFF)
option(OISEAU_BUILD_BENCHMARK "Build benchmarks" OFF)
option(OISEAU_BUILD_COVERAGE "Build with coverage" OFF)
option(
    OISEAU_COVERAGE_AUTO_INSTALL_GCOVR
    "Install the required gcovr version into the build directory when needed"
    ON
)
if(DEFINED OISEAU_BUILD_SHARED)
    set(BUILD_SHARED_LIBS
        "${OISEAU_BUILD_SHARED}"
        CACHE BOOL
        "Build shared libraries"
        FORCE
    )
    unset(OISEAU_BUILD_SHARED CACHE)
endif()
option(BUILD_SHARED_LIBS "Build shared libraries" OFF)
option(
    OISEAU_USE_BUNDLED_OPENBLAS
    "Use bundled static OpenBLAS instead of system BLAS"
    OFF
)
option(
    OISEAU_PRECOMPILE_HEADERS
    "Precompile common STL and xtensor headers"
    OFF
)

# ------------------------------------------------------------------------------
# Dependencies
# ------------------------------------------------------------------------------

add_subdirectory(vendor EXCLUDE_FROM_ALL)

# ------------------------------------------------------------------------------
# Library Target
# ------------------------------------------------------------------------------

add_subdirectory(src)

add_library(oiseau ${OISEAU_CORE_SOURCES})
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
target_link_libraries(oiseau PRIVATE oiseau_deps PUBLIC xtensor spdlog::spdlog)
target_include_directories(
    oiseau
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)
if(OISEAU_BUILD_PLOTTING)
    include(vendor/nanobind.cmake)
    add_library(
        oiseau-plotting
        src/oiseau/plotting/pyplot.cpp
        src/oiseau/plotting/tripcolor.cpp
        src/oiseau/plotting/triplot.cpp
    )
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
    install(TARGETS oiseau-plotting)
endif()

# ------------------------------------------------------------------------------
# Install the library
# ------------------------------------------------------------------------------

install(
    TARGETS oiseau
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
    INCLUDES DESTINATION include
)
if(TARGET openblas_static AND NOT BUILD_SHARED_LIBS)
    install(TARGETS openblas_static ARCHIVE DESTINATION lib)
endif()

install(
    DIRECTORY include/
    DESTINATION include
    FILES_MATCHING
    PATTERN "*.hpp"
    PATTERN "plotting" EXCLUDE
)
if(OISEAU_BUILD_PLOTTING)
    install(
        DIRECTORY include/oiseau/plotting
        DESTINATION include/oiseau
        FILES_MATCHING
        PATTERN "*.hpp"
    )
endif()

# CMAKE Modules

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# ------------------------------------------------------------------------------
# Optional Subdirectories
# ------------------------------------------------------------------------------
if(OISEAU_SANITIZERS)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "OISEAU_SANITIZERS requires GCC or Clang")
    endif()
    target_compile_options(
        oiseau
        PUBLIC
            -fsanitize=address,undefined
            -fno-sanitize-recover=all
            -fno-omit-frame-pointer
    )
    target_link_options(oiseau PUBLIC -fsanitize=address,undefined)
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

set(OISEAU_ENABLED_FEATURES "")
if(OISEAU_BUILD_PLOTTING)
    list(APPEND OISEAU_ENABLED_FEATURES plotting)
endif()
if(OISEAU_BUILD_DEMO)
    list(APPEND OISEAU_ENABLED_FEATURES demos)
endif()
if(OISEAU_BUILD_TEST)
    list(APPEND OISEAU_ENABLED_FEATURES tests)
endif()
if(OISEAU_BUILD_BENCHMARK)
    list(APPEND OISEAU_ENABLED_FEATURES benchmarks)
endif()
if(OISEAU_BUILD_DOCS)
    list(APPEND OISEAU_ENABLED_FEATURES docs)
endif()
if(OISEAU_BUILD_COVERAGE)
    list(APPEND OISEAU_ENABLED_FEATURES coverage)
endif()
if(OISEAU_ENABLED_FEATURES)
    list(JOIN OISEAU_ENABLED_FEATURES ", " OISEAU_FEATURES_TEXT)
else()
    set(OISEAU_FEATURES_TEXT "core only")
endif()

if(BUILD_SHARED_LIBS)
    set(OISEAU_LIBRARY_KIND "shared")
else()
    set(OISEAU_LIBRARY_KIND "static")
endif()

string(
    CONCAT OISEAU_CONFIG_SUMMARY
    "  version   ${PROJECT_VERSION}\n"
    "  build     ${CMAKE_BUILD_TYPE} / ${OISEAU_LIBRARY_KIND}\n"
    "  enabled   ${OISEAU_FEATURES_TEXT}"
)
if(OISEAU_BUILD_COVERAGE)
    string(APPEND OISEAU_CONFIG_SUMMARY "\n  coverage  ${GCOVR_VERSION_LINE}")
endif()

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/OiseauBanner.cmake")
message(NOTICE "${OISEAU_CONFIG_SUMMARY}")
