// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import type { ThemeRegistration } from 'shiki';

export const palette = {
  bg: '#091929',
  panel: '#102438',
  line: '#263e52',
  teal: '#64ffda',
  orange: '#ff9e3e',
  ink: '#e1eafd',
  soft: '#a4b6ce',
  code: '#071421',
  bar: '#11293c',
  literal: '#ffc787',
  codeInk: '#e4f0fb',
};

export const codeTheme: ThemeRegistration = {
  name: 'oiseau',
  type: 'dark',
  colors: {
    'editor.background': palette.code,
    'editor.foreground': palette.codeInk,
  },
  tokenColors: [
    {
      scope: [
        'keyword',
        'storage',
        'entity.name',
        'support',
        'variable.function',
      ],
      settings: { foreground: palette.teal },
    },
    {
      scope: ['string', 'constant.numeric', 'constant.character'],
      settings: { foreground: palette.literal },
    },
    { scope: 'comment', settings: { foreground: palette.soft } },
  ],
};
