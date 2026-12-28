# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

add_executable(oiseau_wasm bindings.cpp)
target_link_libraries(oiseau_wasm PRIVATE oiseau::oiseau)
set_target_properties(
    oiseau_wasm
    PROPERTIES SUFFIX ".mjs" RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}"
)
target_link_options(
    oiseau_wasm
    PRIVATE --bind LINKER:--fatal-warnings -sMODULARIZE -sALLOW_MEMORY_GROWTH
)

configure_file(oiseau.mjs "${PROJECT_BINARY_DIR}/oiseau.mjs" COPYONLY)

if(OISEAU_BUILD_WASM_TEST)
    add_subdirectory(test)
endif()
