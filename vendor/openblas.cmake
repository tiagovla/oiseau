# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

block()
    if(OISEAU_EMSCRIPTEN_BUILD)
        include("${CMAKE_CURRENT_LIST_DIR}/../wasm/vendor/openblas.cmake")
    endif()

    if(OISEAU_OPENBLAS_ROOT)
        set(OPENBLAS_ARCHIVE "${OISEAU_OPENBLAS_ROOT}/lib/libopenblas.a")
        set(OPENBLAS_INCLUDE_DIR "${OISEAU_OPENBLAS_ROOT}/include")
        if(
            NOT EXISTS "${OPENBLAS_ARCHIVE}"
            OR NOT IS_DIRECTORY "${OPENBLAS_INCLUDE_DIR}"
        )
            message(
                FATAL_ERROR
                "OISEAU_OPENBLAS_ROOT must contain lib/libopenblas.a and include/"
            )
        endif()
        add_library(openblas_static STATIC IMPORTED GLOBAL)
        set_target_properties(
            openblas_static
            PROPERTIES
                IMPORTED_LOCATION "${OPENBLAS_ARCHIVE}"
                INTERFACE_INCLUDE_DIRECTORIES "${OPENBLAS_INCLUDE_DIR}"
        )
        return()
    endif()

    set(BUILD_STATIC_LIBS ON)
    set(BUILD_SHARED_LIBS OFF)
    set(BUILD_TESTING OFF)
    set(BUILD_WITHOUT_LAPACK OFF)
    set(BUILD_WITHOUT_LAPACKE ON)
    set(C_LAPACK ON)
    set(NOFORTRAN ON)
    set(DYNAMIC_ARCH ON)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)

    FetchContent_Declare(
        openblas
        EXCLUDE_FROM_ALL
        GIT_REPOSITORY https://github.com/OpenMathLib/OpenBLAS.git
        GIT_TAG ${OPENBLAS_VERSION}
        GIT_SHALLOW 1
    )
    FetchContent_MakeAvailable(openblas)
endblock()
