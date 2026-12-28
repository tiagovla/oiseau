# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

# ------------------------------------------------------------------------------
# Build Configuration
# ------------------------------------------------------------------------------

# Enable compile commands for tools like clangd
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Oiseau uses headers throughout.
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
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

if(CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
    set(OISEAU_EMSCRIPTEN_BUILD ON)
else()
    set(OISEAU_EMSCRIPTEN_BUILD OFF)
endif()
option(
    OISEAU_WASM_BUILD
    "Build the WebAssembly bindings"
    "${OISEAU_EMSCRIPTEN_BUILD}"
)
if(OISEAU_WASM_BUILD AND NOT OISEAU_EMSCRIPTEN_BUILD)
    message(
        FATAL_ERROR
        "OISEAU_WASM_BUILD requires CMAKE_SYSTEM_NAME=Emscripten"
    )
endif()

option(
    OISEAU_SANITIZERS
    "Enable AddressSanitizer and UndefinedBehaviorSanitizer"
    OFF
)
option(OISEAU_USE_SYSTEM_DEPS "Prefer compatible installed dependencies" OFF)
option(OISEAU_BUILD_PLOTTING "Build Python-backed C++ plotting support" ON)
option(OISEAU_BUILD_DEMO "Build demo applications" ON)
option(OISEAU_BUILD_TEST "Build native unit tests" ON)
option(OISEAU_BUILD_WASM_TEST "Test the WebAssembly build" OFF)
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
set(OISEAU_OPENBLAS_ROOT "" CACHE PATH "Prefix of a prebuilt static OpenBLAS")
option(
    OISEAU_PRECOMPILE_HEADERS
    "Precompile common STL and xtensor headers"
    OFF
)
