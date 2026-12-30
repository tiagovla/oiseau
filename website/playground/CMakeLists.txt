# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

cmake_minimum_required(VERSION 4.2)
project(playground LANGUAGES C CXX)

set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(OISEAU_BUILD_DEMO OFF)
set(OISEAU_BUILD_TEST OFF)
set(OISEAU_BUILD_PLOTTING OFF)
set(OISEAU_USE_BUNDLED_OPENBLAS ON)
add_compile_options(-fexceptions)
add_subdirectory(../.. oiseau EXCLUDE_FROM_ALL)

add_executable(dielectric dielectric.cpp)
target_link_libraries(dielectric PRIVATE oiseau::oiseau)
target_include_directories(dielectric PRIVATE ../../demo/wave_propagation)
target_link_options(
    dielectric
    PRIVATE --bind -sMODULARIZE -sALLOW_MEMORY_GROWTH
)
set_target_properties(
    dielectric
    PROPERTIES
        SUFFIX ".mjs"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../public/wasm"
)
