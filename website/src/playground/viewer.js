// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import { plot } from './plot.js';

const page = document.querySelector('#playground');
const form = page.querySelector('form');
const submit = form.querySelector('button[type=submit]');
const reset = form.querySelector('button[type=button]');
const { epsilonReal, epsilonImag } = form.elements;
const canvas = page.querySelector('canvas');
const status = page.querySelector('figcaption');
const time = page.querySelector('.timeline input');
const timeLabel = page.querySelector('.timeline output');
const play = page.querySelector('.timeline button');

let simulation;
let playback;
let worker;

function draw() {
  if (!simulation) return;
  const frame = time.valueAsNumber;
  timeLabel.value = 't = ' + simulation.times[frame].toFixed(3);
  plot(canvas, simulation, frame);
}

function pause() {
  clearInterval(playback);
  playback = undefined;
  play.textContent = 'Play';
}

play.onclick = () => {
  if (playback) return pause();
  if (time.value === time.max) time.value = 0;
  draw();
  play.textContent = 'Pause';
  playback = setInterval(() => {
    time.stepUp();
    draw();
    if (time.value === time.max) pause();
  }, 100);
};

time.oninput = () => {
  pause();
  draw();
};

function updateLabels() {
  for (const input of [epsilonReal, epsilonImag]) {
    form.querySelector(`output[for="${input.id}"]`).value = input.value;
  }
}

function finish(message) {
  worker?.terminate();
  worker = undefined;
  submit.disabled = false;
  status.textContent = message;
}

function showResult({ data }) {
  if (data.error) return finish(data.error);
  simulation = data.result;
  time.max = simulation.times.length - 1;
  time.value = time.max;
  play.disabled = time.disabled = false;
  draw();
  finish(
    'Simulation complete. Press Play or drag the time slider to follow the pulse.'
  );
}

function run() {
  pause();
  worker?.terminate();
  simulation = undefined;
  canvas.getContext('2d').clearRect(0, 0, canvas.width, canvas.height);
  timeLabel.value = '';
  play.disabled = time.disabled = true;
  submit.disabled = true;
  status.textContent = 'Running Oiseau in your browser…';
  updateLabels();

  try {
    worker = new Worker(page.dataset.worker, { type: 'module' });
    worker.onerror = () => finish('Could not load Oiseau. Try running again.');
    worker.onmessage = showResult;
    worker.postMessage({
      epsilonReal: epsilonReal.valueAsNumber,
      epsilonImag: epsilonImag.valueAsNumber,
    });
  } catch (error) {
    finish(error.message);
  }
}

form.oninput = updateLabels;
form.onchange = run;
form.onsubmit = (event) => {
  event.preventDefault();
  run();
};
reset.onclick = () => {
  form.reset();
  run();
};
new ResizeObserver(draw).observe(canvas);
run();
