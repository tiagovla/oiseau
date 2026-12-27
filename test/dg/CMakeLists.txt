# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

add_test(oiseau_test_dg_ade test_ade.cpp)
add_test(oiseau_test_dg_dispersion test_dispersion.cpp)
add_test(oiseau_test_dg_pml test_pml.cpp)
add_test(oiseau_test_dg_oblique_pml test_oblique_pml.cpp)
add_test(oiseau_test_dg_connectivity test_connectivity.cpp)
add_test(oiseau_test_dg_equation test_equation.cpp)
add_test(oiseau_test_dg_field test_field.cpp)
add_test(oiseau_test_dg_geometry test_geometry.cpp)
add_test(oiseau_test_dg_integration test_integration.cpp)
add_test(oiseau_test_dg_mapped_volume test_mapped_volume.cpp)
add_test(oiseau_test_dg_space test_space.cpp)
add_test(oiseau_test_dg_linear_dg test_linear_dg.cpp)
add_test(oiseau_test_dg_plane_wave test_plane_wave.cpp)
add_test(oiseau_test_dg_tfsf test_tfsf.cpp)

target_link_libraries(oiseau_test_dg_integration PRIVATE xtensor_stack)
target_link_libraries(oiseau_test_dg_linear_dg PRIVATE xtensor_stack)

target_include_directories(
    oiseau_test_dg_geometry
    PRIVATE ${PROJECT_SOURCE_DIR}/src
)
target_include_directories(
    oiseau_test_dg_integration
    PRIVATE ${PROJECT_SOURCE_DIR}/src
)

add_subdirectory(nodal)
