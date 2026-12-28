// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import assert from 'node:assert/strict';
import test from 'node:test';
import { pathToFileURL } from 'node:url';

const { Mesh, CellKind, Space, Field, EquationSystem, LinearDG2D, run_rk4 } =
  await import(pathToFileURL(process.argv[2]));

test('PEC cavity reverses the electric field after half a period', () => {
  const mesh = new Mesh(
    [
      [0, 0],
      [1, 0],
      [2, 0],
      [0, 1],
      [1, 1],
      [2, 1],
    ],
    [
      [0, 1, 4, 3],
      [1, 2, 4],
      [2, 5, 4],
    ],
    [CellKind.Quadrilateral, CellKind.Triangle, CellKind.Triangle]
  );
  const space = new Space(mesh, [4, 6, 6]);
  const ez = new Field('Ez');
  const hx = new Field('Hx');
  const hy = new Field('Hy');
  const equations = new EquationSystem(
    [ez, hx, hy],
    ['dt(Ez) == dx(Hy) - dy(Hx)', 'dt(Hx) == -dy(Ez)', 'dt(Hy) == dx(Ez)']
  );
  const cavity = new LinearDG2D(space, equations, {
    wave_speed: 1,
    boundary_state: ([e, x, y]) => [-e, x, y],
  });
  const mode = (x, y) => Math.sin((Math.PI * x) / 2) * Math.sin(Math.PI * y);
  const initial = cavity.initial_state(ez, mode);
  const halfPeriod = 2 / Math.sqrt(5);
  const result = run_rk4(cavity, initial, 0, halfPeriod / 256, 256);
  const groups = result.groups;
  const nodes = space.group_nodes;
  assert.equal(groups.length, 2);
  let error = 0;
  groups.forEach((values, i) => {
    const xy = nodes[i];
    const count = xy.length / 2;
    assert.ok(count > 0);
    assert.equal(values.length, 3 * count);
    for (let node = 0; node < count; node++) {
      const expected = -mode(xy[2 * node], xy[2 * node + 1]);
      error = Math.max(error, Math.abs(values[3 * node] - expected));
    }
  });
  assert.ok(error < 0.03, `Maximum Ez error: ${error}`);
  for (const handle of [
    result,
    initial,
    cavity,
    equations,
    hy,
    hx,
    ez,
    space,
    mesh,
  ])
    handle.delete();
});
