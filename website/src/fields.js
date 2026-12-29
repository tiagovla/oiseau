// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

const canvas = document.querySelector('#surface');
const ctx = canvas.getContext('2d');
const mode = document.querySelector('#mode');
const playButton = document.querySelector('#motion');
const slider = document.querySelector('#time');
const readout = document.querySelector('#stamp');

const width = 800;
const height = 494;
const periodMs = 8500;
const frameMs = 1000 / 25;
const neutral = [13, 48, 69];
const teal = [45, 237, 202];
const orange = [255, 132, 40];

let angle = 0.59;
let phase = 0;
let animation = null;
let lastFrame = 0;

// A standing wave in a rectangular cavity. Both coordinates run from 0 to 1.
function electricField(x, y, m, n, amplitude) {
  return amplitude * Math.sin(m * Math.PI * x) * Math.sin(n * Math.PI * y);
}

function draw() {
  const sin = Math.sin(angle);
  const cos = Math.cos(angle);

  // Rotate around the vertical axis, then tilt the grid toward the viewer.
  function project(x, y, z) {
    return [
      400 + 260 * cos * x - 190 * sin * y,
      229 + 100 * sin * x + 73 * cos * y - 106 * z,
    ];
  }

  ctx.clearRect(0, 0, width, height);
  drawGrid(project);
  drawSurface(project, sin > 0, cos > 0);

  ctx.font = 'italic 19px Georgia';
  ctx.fillStyle = '#a4bfd0';
  ctx.fillText('x', ...project(0, cos > 0 ? 1.19 : -1.19, -1.08));
  ctx.fillText('y', ...project(sin > 0 ? 1.15 : -1.15, 0, -1.08));

  slider.value = Math.round(phase * slider.max);
  readout.textContent = phase.toFixed(2) + ' T';
}

function drawGrid(project) {
  const floor = -0.95;
  function line(start, end, color) {
    ctx.beginPath();
    ctx.lineTo(...start);
    ctx.lineTo(...end);
    ctx.strokeStyle = color;
    ctx.stroke();
  }

  ctx.lineWidth = 1;
  for (let i = -10; i <= 10; i++) {
    const t = i / 10;
    line(project(-1, t, floor), project(1, t, floor), '#2c5666');
    line(project(t, -1, floor), project(t, 1, floor), '#2c5666');
  }
  for (const x of [-1, 1]) {
    for (const y of [-1, 1]) {
      line(project(x, y, floor), project(x, y, 0), '#528097');
    }
  }
}

function drawSurface(project, forwardX, forwardY) {
  const [m, n] = [...mode.value].map(Number);
  const amplitude = Math.cos(2 * Math.PI * phase);
  const columns = 80;
  const rows = 54;

  // Traverse the grid back to front so nearer cells cover farther ones.
  function sampleRow(row) {
    const y = forwardY ? row / rows : 1 - row / rows;
    const points = [];
    for (let column = 0; column <= columns; column++) {
      const x = forwardX ? column / columns : 1 - column / columns;
      const field = electricField(x, y, m, n, amplitude);
      const point = project(2 * x - 1, 2 * y - 1, field);
      points.push({ point, field });
    }
    return points;
  }

  let back = sampleRow(0);
  for (let row = 1; row <= rows; row++) {
    const front = sampleRow(row);
    for (let col = 0; col < columns; col++) {
      drawCell(back[col], back[col + 1], front[col + 1], front[col]);
    }
    back = front;
  }
}

function drawCell(topLeft, topRight, bottomRight, bottomLeft) {
  const field = (topLeft.field + bottomRight.field) / 2;
  const intensity = Math.abs(field) ** 0.68;
  const peak = field > 0 ? teal : orange;
  const rgb = neutral.map((base, i) =>
    Math.round(base * (1 - intensity) + peak[i] * intensity)
  );

  ctx.beginPath();
  for (const corner of [topLeft, topRight, bottomRight, bottomLeft]) {
    ctx.lineTo(...corner.point);
  }
  ctx.closePath();
  ctx.fillStyle = `rgb(${rgb.join(',')})`;
  ctx.fill();
  ctx.lineWidth = 0.85;
  ctx.strokeStyle = field > 0 ? '#90ffdf99' : '#ffbf8899';
  ctx.stroke();
}

function tick(now) {
  animation = requestAnimationFrame(tick);
  const elapsed = now - lastFrame;
  if (elapsed <= frameMs) return;
  lastFrame = now;
  if (canvas.getBoundingClientRect().bottom <= 0) return;

  // Limit the jump after the browser suspends a background tab.
  phase = (phase + Math.min(elapsed, 2 * frameMs) / periodMs) % 1;
  draw();
}

function setPlaying(playing) {
  cancelAnimationFrame(animation);
  animation = playing ? requestAnimationFrame(tick) : null;
  playButton.textContent = playing ? 'Ⅱ' : '▶';
  playButton.setAttribute('aria-label', playing ? 'Pause field' : 'Play field');
}

playButton.onclick = () => setPlaying(animation === null);
slider.oninput = () => {
  setPlaying(false);
  phase = slider.valueAsNumber / slider.max;
  draw();
};
mode.onchange = () => {
  phase = 0;
  draw();
};

function rotate(radians) {
  angle += radians;
  draw();
}

document.querySelector('#turn').onclick = () => rotate(Math.PI / 4);
let dragX;
canvas.onpointerdown = (event) => {
  dragX = event.clientX;
  canvas.setPointerCapture(event.pointerId);
};
canvas.onpointermove = (event) => {
  if (!canvas.hasPointerCapture(event.pointerId)) return;
  rotate((event.clientX - dragX) * 0.009);
  dragX = event.clientX;
};

new ResizeObserver(() => {
  const scale = Math.min(devicePixelRatio, 2);
  canvas.width = canvas.clientWidth * scale;
  canvas.height = canvas.clientHeight * scale;
  ctx.setTransform(canvas.width / width, 0, 0, canvas.height / height, 0, 0);
  draw();
}).observe(canvas);

setPlaying(!matchMedia('(prefers-reduced-motion: reduce)').matches);
