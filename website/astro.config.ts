// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import { fileURLToPath } from 'node:url';
import { execFileSync } from 'node:child_process';
import { defineConfig } from 'astro/config';
import tailwindcss from 'tailwindcss';
import { palette } from './src/theme';

const tailwind = tailwindcss({
  content: ['./src/**/*.astro'],
  theme: {
    extend: {
      colors: { oiseau: palette },
      fontFamily: {
        sans: [
          'Inter',
          'system-ui',
          '-apple-system',
          'BlinkMacSystemFont',
          'Segoe UI',
          'Roboto',
          'Helvetica Neue',
          'Arial',
          'Noto Sans',
          'sans-serif',
          'Apple Color Emoji',
          'Segoe UI Emoji',
          'Segoe UI Symbol',
          'Noto Color Emoji',
        ],
      },
    },
  },
});

export default defineConfig({
  site: 'https://tiagovla.github.io',
  base: process.env.OISEAU_SITE_BASE ?? '/',
  integrations: [
    {
      name: 'docs-search',
      hooks: {
        'astro:build:done': ({ dir }) => {
          for (const section of ['docs', 'theory']) {
            const args = [
              '--site',
              fileURLToPath(dir),
              '--glob',
              `${section}/**/*.html`,
              '--output-subdir',
              `pagefind/${section}`,
            ];
            execFileSync('pagefind', args, { stdio: 'inherit' });
          }
        },
      },
    },
  ],
  vite: {
    css: {
      postcss: {
        plugins: [tailwind],
      },
    },
  },
});
