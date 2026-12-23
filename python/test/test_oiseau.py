# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

import numpy as np
import pytest

from oiseau.dg import EquationSystem, Field, LinearDG2D, Space, dt, dx, run_rk4
from oiseau.mesh import CellKind, Mesh


@pytest.mark.parametrize("boundary_state", [None, lambda interior_trace, normal: interior_trace])
def test_linear_advection_preserves_a_constant_state(boundary_state):
    mesh = Mesh([(0, 0), (1, 0), (0, 1)], [[0, 1, 2]], [CellKind.Triangle])
    space = Space(mesh, order=1)
    field = Field("u")
    equations = EquationSystem([field], [dt(field) == -dx(field)])
    solver = LinearDG2D(space, equations, wave_speed=1.0, boundary_state=boundary_state)
    del space, mesh  # The solver keeps the space alive, and the space retains the mesh.
    initial = solver.initial_state(field, lambda x, y: 2.0)

    (values,) = run_rk4(solver, initial, initial_time=0.0, time_step=0.01, steps=1).groups

    np.testing.assert_allclose(values, np.full((1, 3, 1), 2.0), rtol=0, atol=1e-12)


def test_geometric_matching_couples_disconnected_vertex_ids():
    points = [(0, 0), (1, 0), (1, 1), (-0.2, 1), (1, 0), (2, 0), (2, 1), (1, 1)]
    mesh = Mesh(points, [[0, 1, 2, 3], [4, 5, 6, 7]], [CellKind.Quadrilateral] * 2)
    space = Space(mesh, order=1)
    field = Field("u")
    equations = EquationSystem([field], [dt(field) == -dx(field)])

    def advance(match):
        solver = LinearDG2D(space, equations, wave_speed=1.0, match_nonconforming=match)
        initial = solver.initial_state(field, lambda x, y: max(1.0 - x, 0.0))
        return run_rk4(solver, initial, initial_time=0.0, time_step=0.01, steps=1).groups[0][1]

    np.testing.assert_allclose(advance(False), 0.0, atol=1e-12)
    assert np.max(advance(True)) > 1e-5


def test_mesh_rejects_geometry_with_mismatched_corners():
    with pytest.raises(ValueError):
        Mesh(
            [(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)],
            [[0, 1, 2]],
            [CellKind.Triangle],
            geometry_nodes=[[0, 3, 2, 5, 4, 1]],
        )


def test_quadratic_geometry_independent_of_solution_order():
    mesh = Mesh(
        [(0, 0), (1, 0), (0, 1), (0.5, -0.15), (0.5, 0.5), (0, 0.5)],
        [[0, 1, 2]],
        [CellKind.Triangle],
        geometry_nodes=[[0, 3, 1, 5, 4, 2]],
    )
    low = Space(mesh, order=1)
    high = Space(mesh, order=4)
    assert mesh.geometry_order(0) == 2
    assert low.group_nodes[0].shape == (1, 3, 2)
    assert high.group_nodes[0].shape == (1, 15, 2)
    assert np.min(high.group_nodes[0][:, :, 1]) == pytest.approx(-0.15)

    field = Field("u")
    equations = EquationSystem([field], [dt(field) == -dx(field)])
    solver = LinearDG2D(high, equations, wave_speed=1.0)
    initial = solver.initial_state(field, lambda x, y: x)
    (values,) = run_rk4(solver, initial, initial_time=0.0, time_step=0.01, steps=1).groups
    np.testing.assert_allclose(values[0, :, 0], high.group_nodes[0][0, :, 0] - 0.01, atol=1e-11)
