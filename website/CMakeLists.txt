# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

set(WEBSITE_DIR ${CMAKE_BINARY_DIR}/web)
set(WEBSITE_ENV "OISEAU_DOCS_DIR=${CMAKE_BINARY_DIR}/docs/xml")
if(TARGET coverage)
    list(APPEND WEBSITE_ENV "OISEAU_COVERAGE_DIR=${CMAKE_BINARY_DIR}/coverage")
endif()

add_custom_target(
    website
    COMMAND ${CMAKE_COMMAND} -E remove_directory ${WEBSITE_DIR}
    COMMAND
        ${CMAKE_COMMAND} -E env ${WEBSITE_ENV} npm run build -- --outDir
        ${WEBSITE_DIR}
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Building the Astro website and API reference"
    VERBATIM
)

add_custom_target(
    playground
    COMMAND
        emcmake ${CMAKE_COMMAND} -S ${CMAKE_CURRENT_SOURCE_DIR}/playground -B
        ${CMAKE_BINARY_DIR}/playground -G Ninja -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}/playground
    COMMENT "Building the dielectric playground"
    VERBATIM
)
add_dependencies(website docs playground)

if(TARGET coverage)
    add_dependencies(website coverage)
endif()

add_custom_command(
    TARGET website
    POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E echo "To serve the website,"
    COMMAND
        ${CMAKE_COMMAND} -E echo
        "run python -m http.server 8080 --directory ${WEBSITE_DIR}"
    COMMAND
        ${CMAKE_COMMAND} -E echo
        "and open http://localhost:8080 in your browser"
    COMMENT "Serving the website"
)
