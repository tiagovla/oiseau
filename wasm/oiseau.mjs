// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import createOiseau from './oiseau_wasm.mjs';

export const {
  CellKind,
  Mesh,
  Space,
  Field,
  Equation,
  EquationSystem: NativeEquationSystem,
  LinearExpression,
  State,
  LinearDG1D,
  LinearDG2D,
  dt,
  dx,
  dy,
  value,
} = await createOiseau();

export function run_rk4(solver, state, initial_time, time_step, steps) {
  return solver.run_rk4(state, initial_time, time_step, steps);
}

const derivatives = {
  dt,
  dx,
  dy,
};

function parseExpression(text, fields, keep) {
  // Consume one signed term at a time. Only the first sign is optional.
  const coefficient = /^((?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\*\s*/;
  const derivative = /^(dt|dx|dy)\s*\(\s*([A-Za-z_]\w*)\s*\)/;
  const identifier = /^[A-Za-z_]\w*/;
  let rest = text.trim();
  let sum;
  do {
    const sign = rest[0];
    if (sign === '+' || sign === '-') rest = rest.slice(1).trimStart();
    else if (sum) throw new SyntaxError('Expected + or - before ' + rest);

    const factor = coefficient.exec(rest);
    if (factor) rest = rest.slice(factor[0].length);
    const call = derivative.exec(rest);
    const name = call ? call[2] : identifier.exec(rest)?.[0];
    if (!name)
      throw new SyntaxError('Expected a field or derivative in ' + text);
    const field = fields.get(name);
    if (!field) throw new SyntaxError('Unknown field ' + name);
    rest = rest.slice(call ? call[0].length : name.length).trimStart();

    const operation = call ? derivatives[call[1]] : value;
    let term = keep(operation(field));
    if (factor) {
      const scale = Number(factor[1]);
      if (!Number.isFinite(scale))
        throw new SyntaxError('Invalid coefficient ' + factor[1]);
      term = keep(term.mul(scale));
    }
    if (!sum) sum = sign === '-' ? keep(term.neg()) : term;
    else sum = keep(sign === '-' ? sum.sub(term) : sum.add(term));
  } while (rest);
  return sum;
}

function parseEquation(source, fields, keep) {
  const sides = source.split(/==?/);
  if (sides.length !== 2)
    throw new SyntaxError('Expected one equality in ' + source);
  const left = parseExpression(sides[0], fields, keep);
  const right = parseExpression(sides[1], fields, keep);
  return keep(left.eq(right));
}

// Embind requires its original constructor. Intercept only string equations.
export const EquationSystem = new Proxy(NativeEquationSystem, {
  construct(System, [fields, equations]) {
    if (equations.every((eq) => typeof eq !== 'string'))
      return new System(fields, equations);
    const names = new Map(fields.map((field) => [field.name, field]));
    if (names.size !== fields.length)
      throw new SyntaxError('Duplicate field name');
    // The native system copies equations. Release only handles created here.
    const temporary = [];
    function keep(handle) {
      temporary.push(handle);
      return handle;
    }
    try {
      return new System(
        fields,
        equations.map((eq) =>
          typeof eq === 'string' ? parseEquation(eq, names, keep) : eq
        )
      );
    } finally {
      for (const handle of temporary) handle.delete();
    }
  },
});
