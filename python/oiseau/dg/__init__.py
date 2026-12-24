# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""Discontinuous Galerkin spaces, equations, and time stepping."""

from ..cpp.dg import (
    Equation,
    EquationSystem,
    Field,
    IncidentField,
    LinearDG2D,
    LinearExpression,
    Pole,
    Problem,
    Space,
    State,
    TFSF,
    conjugate_pair,
    dt,
    dx,
    dy,
    gaussian,
    modulated_gaussian,
    plane_wave_te,
    plane_wave_tm,
    run_rk4,
)

__all__ = [
    "Equation",
    "EquationSystem",
    "Field",
    "IncidentField",
    "LinearDG2D",
    "LinearExpression",
    "Pole",
    "Problem",
    "Space",
    "State",
    "TFSF",
    "conjugate_pair",
    "dt",
    "dx",
    "dy",
    "gaussian",
    "modulated_gaussian",
    "plane_wave_te",
    "plane_wave_tm",
    "run_rk4",
]
