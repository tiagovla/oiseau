// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import createPlayground from './wasm/dielectric.mjs';

self.onmessage = async ({ data: { epsilonReal, epsilonImag } }) => {
  try {
    const { simulate } = await createPlayground();
    self.postMessage({ result: simulate(epsilonReal, epsilonImag) });
  } catch (error) {
    self.postMessage({
      error: error.message || 'Could not run the simulation.',
    });
  }
};
