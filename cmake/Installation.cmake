# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

include(CMakePackageConfigHelpers)

set(package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/oiseau")
install(TARGETS oiseau EXPORT OiseauTargets)
install(EXPORT OiseauTargets NAMESPACE oiseau:: DESTINATION "${package_dir}")
install(
    DIRECTORY include/
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING
    PATTERN "*.hpp"
    PATTERN "plotting" EXCLUDE
)

if(NOT BUILD_SHARED_LIBS AND TARGET openblas_static)
    set(OISEAU_INSTALL_OPENBLAS ON)
    install(
        FILES "$<TARGET_FILE:openblas_static>"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RENAME
            "${CMAKE_STATIC_LIBRARY_PREFIX}oiseau_openblas${CMAKE_STATIC_LIBRARY_SUFFIX}"
    )
endif()

if(OISEAU_BUILD_PLOTTING)
    # Python supplies its own headers. robin_map is private to the nanobind runtime.
    set_target_properties(
        ${OISEAU_NANOBIND_TARGET}
        PROPERTIES
            EXPORT_NAME nanobind
            INTERFACE_INCLUDE_DIRECTORIES
                "$<BUILD_INTERFACE:${NB_DIR}/include>;$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
            INTERFACE_LINK_LIBRARIES Python::Python
    )
    install(
        TARGETS oiseau-plotting ${OISEAU_NANOBIND_TARGET}
        EXPORT OiseauPlottingTargets
    )
    install(
        EXPORT OiseauPlottingTargets
        NAMESPACE oiseau::
        DESTINATION "${package_dir}"
    )
    install(
        DIRECTORY include/oiseau/plotting
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/oiseau"
        FILES_MATCHING
        PATTERN "*.hpp"
    )
    install(
        DIRECTORY "${NB_DIR}/include/nanobind"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    )
endif()

configure_package_config_file(
    "${CMAKE_CURRENT_LIST_DIR}/oiseauConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/oiseauConfig.cmake"
    INSTALL_DESTINATION "${package_dir}"
    PATH_VARS CMAKE_INSTALL_LIBDIR
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/oiseauConfigVersion.cmake"
    COMPATIBILITY SameMinorVersion
)
install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/oiseauConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/oiseauConfigVersion.cmake"
    DESTINATION "${package_dir}"
)
