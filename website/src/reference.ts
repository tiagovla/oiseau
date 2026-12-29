// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import { compounds } from './docs';

const labels: Record<string, string> = {
  namespace: 'Namespaces',
  class: 'Classes',
  struct: 'Structs',
  concept: 'Concepts',
  file: 'Files',
  dir: 'Directories',
  group: 'Groups',
  page: 'Pages',
  union: 'Unions',
  interface: 'Interfaces',
};

export const guide = compounds.find(({ id }) => id === 'indexpage');
export const symbols = compounds.filter((item) => item !== guide);
const byKind = Map.groupBy(symbols, (item) => item.kind);

// Keep the navigation order above, then include any additional Doxygen kinds.
const kinds = new Set([...Object.keys(labels), ...byKind.keys()]);
export const groups: { label: string; items: typeof symbols }[] = [];
for (const kind of kinds) {
  const items = byKind.get(kind);
  if (!items) continue;
  items.sort((a, b) => a.name.localeCompare(b.name));
  groups.push({ label: labels[kind] ?? kind, items });
}
