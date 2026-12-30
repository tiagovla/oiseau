// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

export function plot(canvas, simulation, frame) {
  const { x: nodes, fields } = simulation;
  const maxAmplitude = 1.6;
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const ratio = window.devicePixelRatio;
  canvas.width = width * ratio;
  canvas.height = height * ratio;

  const ctx = canvas.getContext('2d');
  ctx.scale(ratio, ratio);
  const left = 48;
  const right = width - 20;
  const halfHeight = height / 2 - 44;
  const x = (position) => left + ((right - left) * position) / 2;
  const y = (value) => height / 2 - (halfHeight * value) / maxAmplitude;
  const boundary = x(1);

  ctx.fillStyle = '#163046';
  ctx.fillRect(boundary, 0, width - boundary, height);
  ctx.fillStyle = '#a4b6ce';
  ctx.font = '13px system-ui';
  ctx.textAlign = 'center';
  ctx.fillText('Vacuum', (left + boundary) / 2, 24);
  ctx.fillText('Glass', (boundary + right) / 2, 24);
  for (const position of [0, 1, 2])
    ctx.fillText(position, x(position), height - 14);

  ctx.textAlign = 'right';
  for (const tick of [-maxAmplitude, 0, maxAmplitude]) {
    ctx.fillText(tick, left - 10, y(tick) + 4);
    ctx.fillStyle = tick === 0 ? '#547189' : '#30465c';
    ctx.fillRect(left, y(tick), right - left, 1);
    ctx.fillStyle = '#a4b6ce';
  }
  ctx.fillRect(boundary, 34, 1, height - 68);

  function trace(values, color, dash) {
    ctx.beginPath();
    nodes.forEach((position, i) => ctx.lineTo(x(position), y(values[i])));
    ctx.lineWidth = 2.5;
    ctx.strokeStyle = color;
    ctx.setLineDash(dash);
    ctx.stroke();
  }
  trace(fields.Ey[frame], '#64ffda', []);
  trace(fields.Hz[frame], '#ff9e3e', [7, 5]);
}
