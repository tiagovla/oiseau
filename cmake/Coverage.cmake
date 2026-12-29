# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

if(NOT OISEAU_BUILD_TEST)
    message(FATAL_ERROR "Coverage requires OISEAU_BUILD_TEST=ON")
endif()
target_compile_options(oiseau PUBLIC "$<BUILD_INTERFACE:--coverage>")
target_link_options(oiseau PUBLIC "$<BUILD_INTERFACE:--coverage>")

# Check for the gcovr version required for coverage reports.
set(OISEAU_GCOVR_VERSION "8.9")
find_program(GCOVR_EXECUTABLE gcovr)
set(OISEAU_GCOVR_VERSION_OK FALSE)
if(GCOVR_EXECUTABLE)
    execute_process(
        COMMAND "${GCOVR_EXECUTABLE}" --version
        OUTPUT_VARIABLE GCOVR_VERSION_OUTPUT
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE GCOVR_VERSION_RESULT
    )
    string(
        REGEX MATCH "^gcovr [^ \r\n]+"
        GCOVR_VERSION_LINE
        "${GCOVR_VERSION_OUTPUT}"
    )
    if(
        GCOVR_VERSION_RESULT EQUAL 0
        AND "${GCOVR_VERSION_LINE}" STREQUAL "gcovr ${OISEAU_GCOVR_VERSION}"
    )
        set(OISEAU_GCOVR_VERSION_OK TRUE)
    endif()
endif()

if(NOT OISEAU_GCOVR_VERSION_OK)
    if(NOT OISEAU_COVERAGE_AUTO_INSTALL_GCOVR)
        message(
            FATAL_ERROR
            "Coverage reporting requires gcovr ${OISEAU_GCOVR_VERSION}; found: ${GCOVR_VERSION_LINE}. "
            "Install gcovr ${OISEAU_GCOVR_VERSION} or enable OISEAU_COVERAGE_AUTO_INSTALL_GCOVR."
        )
    endif()

    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    set(OISEAU_GCOVR_VENV
        "${CMAKE_BINARY_DIR}/_deps/gcovr-${OISEAU_GCOVR_VERSION}"
    )
    set(OISEAU_GCOVR_PYTHON "${OISEAU_GCOVR_VENV}/bin/python")
    set(OISEAU_GCOVR_EXECUTABLE "${OISEAU_GCOVR_VENV}/bin/gcovr")
    set(OISEAU_GCOVR_VENV_OK FALSE)

    if(EXISTS "${OISEAU_GCOVR_EXECUTABLE}")
        execute_process(
            COMMAND "${OISEAU_GCOVR_EXECUTABLE}" --version
            OUTPUT_VARIABLE OISEAU_GCOVR_VENV_VERSION_OUTPUT
            OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE OISEAU_GCOVR_VENV_VERSION_RESULT
        )
        string(
            REGEX MATCH "^gcovr [^ \r\n]+"
            OISEAU_GCOVR_VENV_VERSION_LINE
            "${OISEAU_GCOVR_VENV_VERSION_OUTPUT}"
        )
        if(
            OISEAU_GCOVR_VENV_VERSION_RESULT EQUAL 0
            AND "${OISEAU_GCOVR_VENV_VERSION_LINE}"
                STREQUAL
                "gcovr ${OISEAU_GCOVR_VERSION}"
        )
            set(OISEAU_GCOVR_VENV_OK TRUE)
        endif()
    endif()

    if(NOT OISEAU_GCOVR_VENV_OK)
        message(
            NOTICE
            "oiseau: Installing gcovr ${OISEAU_GCOVR_VERSION} into ${OISEAU_GCOVR_VENV}"
        )
        execute_process(
            COMMAND "${Python3_EXECUTABLE}" -m venv "${OISEAU_GCOVR_VENV}"
            RESULT_VARIABLE OISEAU_GCOVR_VENV_RESULT
            ERROR_VARIABLE OISEAU_GCOVR_VENV_ERROR
        )
        if(NOT OISEAU_GCOVR_VENV_RESULT EQUAL 0)
            message(
                FATAL_ERROR
                "Could not create the gcovr virtual environment: ${OISEAU_GCOVR_VENV_ERROR}"
            )
        endif()

        execute_process(
            COMMAND
                "${OISEAU_GCOVR_PYTHON}" -m pip install
                --disable-pip-version-check --upgrade
                "gcovr==${OISEAU_GCOVR_VERSION}"
            RESULT_VARIABLE OISEAU_GCOVR_INSTALL_RESULT
            ERROR_VARIABLE OISEAU_GCOVR_INSTALL_ERROR
        )
        if(NOT OISEAU_GCOVR_INSTALL_RESULT EQUAL 0)
            message(
                FATAL_ERROR
                "Could not install gcovr ${OISEAU_GCOVR_VERSION}: ${OISEAU_GCOVR_INSTALL_ERROR}. "
                "Check Python's venv/pip support and network access, or install gcovr ${OISEAU_GCOVR_VERSION} manually."
            )
        endif()
    endif()

    set(GCOVR_EXECUTABLE "${OISEAU_GCOVR_EXECUTABLE}")
    execute_process(
        COMMAND "${GCOVR_EXECUTABLE}" --version
        OUTPUT_VARIABLE GCOVR_VERSION_OUTPUT
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE GCOVR_VERSION_RESULT
    )
    string(
        REGEX MATCH "^gcovr [^ \r\n]+"
        GCOVR_VERSION_LINE
        "${GCOVR_VERSION_OUTPUT}"
    )
    if(
        NOT GCOVR_VERSION_RESULT EQUAL 0
        OR NOT "${GCOVR_VERSION_LINE}" STREQUAL "gcovr ${OISEAU_GCOVR_VERSION}"
    )
        message(
            FATAL_ERROR
            "Expected gcovr ${OISEAU_GCOVR_VERSION} after installation; found: ${GCOVR_VERSION_LINE}"
        )
    endif()
endif()

message(
    VERBOSE
    "oiseau: gcovr found: ${GCOVR_EXECUTABLE} (${GCOVR_VERSION_LINE})"
)

# Use gcov from the same GCC version that generated the coverage data.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    string(
        REGEX MATCH "^[0-9]+"
        OISEAU_GCC_VERSION_MAJOR
        "${CMAKE_CXX_COMPILER_VERSION}"
    )
    find_program(
        OISEAU_GCOV_EXECUTABLE
        NAMES "gcov-${OISEAU_GCC_VERSION_MAJOR}" gcov
    )
else()
    find_program(OISEAU_GCOV_EXECUTABLE NAMES gcov)
endif()
if(NOT OISEAU_GCOV_EXECUTABLE)
    message(FATAL_ERROR "Could not find gcov for coverage reporting")
endif()

# Coverage output directory
set(COVERAGE_DIR ${CMAKE_BINARY_DIR}/coverage)

# Define the custom target
add_custom_target(coverage COMMENT "Building and generating coverage report")

# PRE_BUILD: clean previous coverage data
add_custom_command(
    TARGET coverage
    PRE_BUILD
    COMMAND ${CMAKE_COMMAND} -E echo "Cleaning previous coverage data..."
    COMMAND ${CMAKE_COMMAND} -E remove_directory ${COVERAGE_DIR}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${COVERAGE_DIR}
)

# POST_BUILD: run tests and generate report
add_custom_command(
    TARGET coverage
    POST_BUILD
    COMMAND
        ${CMAKE_COMMAND} -E echo
        "Running tests and generating coverage report..."
    COMMAND
        ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
        --output-on-failure --no-tests=error
    COMMAND
        "${GCOVR_EXECUTABLE}" --gcov-executable "${OISEAU_GCOV_EXECUTABLE}"
        --gcov-object-directory "${CMAKE_BINARY_DIR}" --delete --filter
        ${CMAKE_SOURCE_DIR}/src/ --filter ${CMAKE_SOURCE_DIR}/include/ --json
        ${COVERAGE_DIR}/report.json --json-summary ${COVERAGE_DIR}/summary.json
        --html-details ${COVERAGE_DIR}/index.html --html-theme github.dark-blue
        ${CMAKE_BINARY_DIR}
    COMMAND
        ${CMAKE_COMMAND} -E rename ${COVERAGE_DIR}/index.css
        ${COVERAGE_DIR}/gcovr.css
    COMMAND
        ${CMAKE_COMMAND} -E copy ${CMAKE_SOURCE_DIR}/website/coverage/custom.css
        ${COVERAGE_DIR}/index.css
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
