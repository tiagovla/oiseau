// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import assert from 'node:assert/strict';
import test from 'node:test';
import { lineCoverage, lineState, percent } from '../src/coverage.ts';

test('template instantiations share a source line but retain distinct coverage', () => {
  const lines = lineCoverage({
    file: 'include/oiseau/example.hpp',
    functions: [],
    lines: [
      { line_number: 7, count: 3, branches: [{ count: 2 }, { count: 1 }] },
      { line_number: 7, count: 0, branches: [{ count: 0 }] },
      { line_number: 8, count: 0, branches: [] },
      { line_number: 10, count: 1, branches: [] },
    ],
  });

  assert.deepEqual(lines.get(7), {
    hits: 1,
    instances: 2,
    count: 3,
    branchHits: 2,
    branchTotal: 3,
  });
  assert.equal(lines.get(8)?.hits, 0);
  assert.equal(lines.has(9), false);
  assert.equal(lineState(lines.get(7)), 'partial');
  assert.equal(lineState(lines.get(8)), 'missed');
  assert.equal(lineState(lines.get(9)), 'unmeasured');
  assert.equal(lineState(lines.get(10)), 'covered');
});

test('no branches is distinct from zero covered branches', () => {
  assert.equal(percent(null), '—');
  assert.equal(percent(0), '0.0%');
});
