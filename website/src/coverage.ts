// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import { readFileSync, realpathSync } from 'node:fs';
import { resolve, sep } from 'node:path';

interface GcovrLine {
  line_number: number;
  count: number;
  branches: { count: number }[];
}

interface GcovrFunction {
  demangled_name: string;
  lineno: number;
  execution_count: number;
  blocks_percent: number | null;
}

interface GcovrReportFile {
  file: string;
  lines: GcovrLine[];
  functions: GcovrFunction[];
}

interface CoverageStats {
  line_total: number;
  line_covered: number;
  line_percent: number | null;
  function_total: number;
  function_covered: number;
  function_percent: number | null;
  branch_total: number;
  branch_covered: number;
  branch_percent: number | null;
}

interface GcovrSummary extends CoverageStats {
  files: (CoverageStats & { filename: string })[];
}

const directory = process.env.OISEAU_COVERAGE_DIR;

function readJson<T>(filename: string): T | undefined {
  if (!directory) return undefined;
  return JSON.parse(readFileSync(resolve(directory, filename), 'utf8'));
}

export const coverageTotals = readJson<GcovrSummary>('summary.json');
const coverageReport = readJson<{ files: GcovrReportFile[] }>('report.json');
const summaries = new Map(
  coverageTotals?.files.map((file) => [file.filename, file])
);

export const coverageFiles = (coverageReport?.files ?? []).map((report) => {
  const path = report.file;
  const summary = summaries.get(path);
  if (!summary) throw new Error(`Coverage summary has no entry for ${path}`);
  const parts = path.split('/');
  const invalidPart = parts.some(
    (part) => !/^[\w.-]+$/.test(part) || part === '.' || part === '..'
  );
  if (!/^(src|include)\//.test(path) || invalidPart) {
    throw new Error(`Invalid coverage source path: ${path}`);
  }
  return { ...report, ...summary };
});

export function readSource(path: string): string {
  const root = resolve(process.cwd(), '..');
  const source = realpathSync(resolve(root, path));
  if (
    !summaries.has(path) ||
    !['src', 'include'].some((dir) =>
      source.startsWith(resolve(root, dir) + sep)
    )
  ) {
    throw new Error(`Invalid coverage source path: ${path}`);
  }
  return readFileSync(source, 'utf8');
}

interface LineCoverage {
  hits: number;
  instances: number;
  count: number;
  branchHits: number;
  branchTotal: number;
}

export function lineState(metric?: LineCoverage) {
  if (!metric) return 'unmeasured';
  if (metric.hits === 0) return 'missed';
  if (metric.hits === metric.instances) return 'covered';
  return 'partial';
}

export function lineCoverage(file: GcovrReportFile) {
  const result = new Map<number, LineCoverage>();
  for (const line of file.lines) {
    const metric = result.get(line.line_number) ?? {
      hits: 0,
      instances: 0,
      count: 0,
      branchHits: 0,
      branchTotal: 0,
    };
    metric.instances += 1;
    metric.hits += line.count > 0 ? 1 : 0;
    metric.count += line.count;
    metric.branchTotal += line.branches.length;
    metric.branchHits += line.branches.filter(
      (branch) => branch.count > 0
    ).length;
    result.set(line.line_number, metric);
  }
  return result;
}

export function percent(value: number | null | undefined): string {
  return typeof value === 'number' ? `${value.toFixed(1)}%` : '—';
}

export function metrics(stats: CoverageStats) {
  const labels = { line: 'Lines', function: 'Functions', branch: 'Branches' };
  return (['line', 'function', 'branch'] as const).map((key) => {
    const covered = stats[`${key}_covered`].toLocaleString('en-US');
    const total = stats[`${key}_total`].toLocaleString('en-US');
    return {
      name: labels[key],
      value: stats[`${key}_percent`],
      ratio: `${covered} / ${total}`,
    };
  });
}
