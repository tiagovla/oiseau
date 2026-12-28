# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

set(OISEAU_ENABLED_FEATURES "")
if(OISEAU_BUILD_PLOTTING)
    list(APPEND OISEAU_ENABLED_FEATURES plotting)
endif()
if(OISEAU_BUILD_DEMO)
    list(APPEND OISEAU_ENABLED_FEATURES demos)
endif()
if(OISEAU_WASM_BUILD)
    list(APPEND OISEAU_ENABLED_FEATURES wasm)
endif()
if(OISEAU_BUILD_TEST OR OISEAU_BUILD_WASM_TEST)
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

message(NOTICE "${OISEAU_CONFIG_SUMMARY}")
