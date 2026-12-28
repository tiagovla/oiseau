# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

cmake_minimum_required(VERSION 4.2)

project(oiseau VERSION 0.1.0 LANGUAGES C CXX)

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(GNUInstallDirs)
include(Options)

if(OISEAU_BUILD_TEST OR OISEAU_BUILD_WASM_TEST)
    include(CTest)
    enable_testing()
endif()

add_subdirectory(vendor)
if(OISEAU_BUILD_PLOTTING)
    include(vendor/nanobind.cmake)
endif()

add_subdirectory(src)

if(OISEAU_WASM_BUILD)
    add_subdirectory(wasm)
elseif(NOT OISEAU_BUILD_PYTHON_EXTENSION)
    include(Installation)
endif()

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
    add_subdirectory(test)
endif()

if(OISEAU_BUILD_BENCHMARK)
    add_subdirectory(benchmark)
endif()

if(OISEAU_BUILD_DOCS)
    add_subdirectory(doc)
endif()

if(OISEAU_BUILD_DOCS AND OISEAU_BUILD_TEST)
    add_subdirectory(website)
endif()

include(OiseauBanner)
include(Summary)
