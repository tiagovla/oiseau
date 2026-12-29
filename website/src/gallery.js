// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

const teal = '#64ffda';
const orange = '#ff9e3e';
const tau = 2 * Math.PI;

function line(ctx, points, color, width = 1) {
  ctx.beginPath();
  for (const [x, y] of points) ctx.lineTo(x, y);
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.stroke();
}

function segment(ctx, x1, y1, x2, y2, color = '#142d42', width = 1) {
  const start = [x1, y1];
  const end = [x2, y2];
  line(ctx, [start, end], color, width);
}

function drawDiagram(canvas, key) {
  canvas.width = 720;
  canvas.height = 344;
  const ctx = canvas.getContext('2d');

  ctx.fillStyle = '#071829';
  ctx.fillRect(0, 0, 720, 344);
  for (let x = 0; x < 720; x += 36) segment(ctx, x, 0, x, 344);
  for (let y = 0; y < 344; y += 36) segment(ctx, 0, y, 720, y);

  if (key === 'pec_cavity_2d') drawCavity2D(ctx);
  if (key === 'pec_cavity_3d') drawCavity3D(ctx);
  if (key === 'dielectric_interface_1d') drawInterface(ctx);
}

function drawCavity2D(ctx) {
  for (let cell = 0; cell < 6; cell++) {
    const x = 172 + 188 * (cell % 3);
    const y = cell < 3 ? 101 : 243;
    const color = cell % 2 ? orange : teal;
    const gradient = ctx.createRadialGradient(x, y, 0, x, y, 102);
    gradient.addColorStop(0, color);
    gradient.addColorStop(1, color + '00');
    ctx.fillStyle = gradient;
    ctx.fillRect(x - 94, y - 71, 188, 142);
    for (let ring = 1; ring < 7; ring++) {
      ctx.beginPath();
      ctx.ellipse(x, y, 13 * ring, 10 * ring, 0, 0, tau);
      ctx.strokeStyle = '#01182788';
      ctx.lineWidth = 1.5;
      ctx.stroke();
    }
  }
  ctx.strokeStyle = '#95b6cc';
  ctx.strokeRect(78, 30, 564, 284);
}

function drawCavity3D(ctx) {
  for (let row = 0; row <= 16; row++) {
    const points = [];
    for (let sample = 0; sample <= 60; sample++) {
      const x = 105 + 6 * sample + row * 9;
      const y = 155 - 1.7 * sample + 9 * row;
      const wave =
        65 * Math.sin((sample * Math.PI) / 30) * Math.sin((row * Math.PI) / 16);
      points.push([x, y + wave]);
    }
    line(ctx, points, row < 8 ? teal : orange, 2);
  }
  const corners = [
    [105, 155],
    [465, 53],
    [609, 99],
    [249, 201],
  ];
  for (const z of [0, 120]) {
    const face = corners.map(([x, y]) => [x, y + z]);
    line(ctx, [...face, face[0]], '#b2d7ef99', 2);
  }
  for (const [x, y] of corners) segment(ctx, x, y, x, y + 120, '#b2d7ef99', 2);
}

function drawInterface(ctx) {
  ctx.fillStyle = '#22547055';
  ctx.fillRect(360, 0, 360, 344);
  segment(ctx, 360, 0, 360, 344, '#55859f', 2);
  function pulse(center, amplitude, decay, color) {
    const points = Array.from({ length: 720 }, (_, x) => {
      const field = amplitude * Math.exp(-((x / 720 - center) ** 2) * decay);
      return [x, 172 - 113 * field];
    });
    line(ctx, points, color, 4);
  }
  pulse(0.69, 0.82, 450, orange);
  pulse(0.31, -0.38, 160, teal);
}

const cards = document.querySelectorAll('#gallery .card');
const filters = document.querySelectorAll('.filters button');

for (const card of cards) {
  const dialog = document.getElementById(card.getAttribute('aria-controls'));
  drawDiagram(card.querySelector('canvas'), dialog.id);
  card.onclick = () => {
    drawDiagram(dialog.querySelector('canvas'), dialog.id);
    dialog.showModal();
  };
}

for (const button of filters) {
  button.onclick = () => {
    const dimension = button.textContent;
    for (const filter of filters)
      filter.setAttribute('aria-pressed', String(filter === button));
    for (const card of cards)
      card.hidden = dimension !== 'All' && card.dataset.dimension !== dimension;
  };
}
