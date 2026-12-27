# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

target_sources(
    oiseau
    PRIVATE
        oiseau/dg/connectivity/connectivity.cpp
        oiseau/dg/connectivity/mortar.cpp
        oiseau/dg/geometry/geometry.cpp
        oiseau/dg/integration/integration.cpp
        oiseau/dg/integration/mapped_volume.cpp
        oiseau/dg/integration/quadrature.cpp
        oiseau/dg/nodal/ref_element.cpp
        oiseau/dg/nodal/ref_hexahedron.cpp
        oiseau/dg/nodal/ref_line.cpp
        oiseau/dg/nodal/ref_quadrilateral.cpp
        oiseau/dg/nodal/ref_tetrahedron.cpp
        oiseau/dg/nodal/ref_triangle.cpp
        oiseau/dg/physics/dispersion.cpp
        oiseau/dg/physics/plane_wave.cpp
        oiseau/dg/physics/pml.cpp
        oiseau/dg/solver/incident_source.cpp
        oiseau/dg/solver/linear_dg.cpp
        oiseau/dg/solver/local/auxiliary_layout.cpp
        oiseau/dg/solver/local/local_compiler.cpp
        oiseau/dg/solver/local/local_operators.cpp
        oiseau/dg/space.cpp
        oiseau/io/gmsh.cpp
        oiseau/io/gmsh_file.cpp
        oiseau/mesh/cell.cpp
        oiseau/mesh/geometry.cpp
        oiseau/mesh/mesh.cpp
        oiseau/mesh/region.cpp
        oiseau/mesh/topology.cpp
        oiseau/utils/integration.cpp
        oiseau/utils/logging.cpp
)

if(TARGET oiseau-plotting)
    target_sources(
        oiseau-plotting
        PRIVATE
            oiseau/plotting/pyplot.cpp
            oiseau/plotting/tripcolor.cpp
            oiseau/plotting/triplot.cpp
    )
endif()
