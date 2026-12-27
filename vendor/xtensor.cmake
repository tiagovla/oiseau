# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

FetchContent_Declare(
    xtl
    GIT_REPOSITORY https://github.com/xtensor-stack/xtl.git
    GIT_TAG ${XTL_VERSION}
    GIT_SHALLOW 1
    GIT_PROGRESS 1
)

FetchContent_Declare(
    xtensor
    GIT_REPOSITORY https://github.com/xtensor-stack/xtensor.git
    GIT_TAG ${XTENSOR_VERSION}
    GIT_SHALLOW 1
    GIT_PROGRESS 1
)

# The installed xtensor-blas package can resolve its own BLAS and LAPACK libraries.
FetchContent_Declare(
    xtensor-blas
    GIT_REPOSITORY https://github.com/xtensor-stack/xtensor-blas
    GIT_TAG ${XTENSOR-BLAS_VERSION}
    GIT_SHALLOW 1
    GIT_PROGRESS 1
)

if(OISEAU_USE_SYSTEM_DEPS)
    find_package(xtensor ${XTENSOR_VERSION} CONFIG QUIET GLOBAL)
    if(TARGET xtensor AND NOT OISEAU_USE_BUNDLED_OPENBLAS)
        find_package(xtensor-blas ${XTENSOR-BLAS_VERSION} CONFIG QUIET GLOBAL)
    endif()
endif()

if(NOT TARGET xtensor)
    FetchContent_MakeAvailable(xtl xtensor)
else()
    # The fetched xtensor-blas checks the uppercase version variables.
    set(XTENSOR_VERSION_MAJOR "${xtensor_VERSION_MAJOR}")
    set(XTENSOR_VERSION_MINOR "${xtensor_VERSION_MINOR}")
    set(XTENSOR_VERSION_PATCH "${xtensor_VERSION_PATCH}")
endif()
if(NOT TARGET xtensor-blas)
    FetchContent_MakeAvailable(xtensor-blas)
endif()

add_library(xtensor_stack INTERFACE)
target_link_libraries(xtensor_stack INTERFACE xtl xtensor xtensor-blas)
include(blas.cmake)

# xtensor-blas 0.23 reads the BLAS implementation before its configuration header.
target_compile_definitions(xtensor_stack INTERFACE HAVE_CBLAS=1)

get_target_property(XTL_INCLUDES xtl INTERFACE_INCLUDE_DIRECTORIES)
get_target_property(XTENSOR_INCLUDES xtensor INTERFACE_INCLUDE_DIRECTORIES)
get_target_property(
    XTENSOR_BLAS_INCLUDES
    xtensor-blas
    INTERFACE_INCLUDE_DIRECTORIES
)

target_include_directories(
    xtensor_stack
    SYSTEM
    INTERFACE ${XTL_INCLUDES} ${XTENSOR_INCLUDES} ${XTENSOR_BLAS_INCLUDES}
)
