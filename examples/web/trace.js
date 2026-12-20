import init, { prepare } from "./pkg/web.js";
import {
  optimum,
  polygon,
  profit,
  scenarios,
  solve,
  violation,
} from "./production.js";

const el = (id) => document.getElementById(id);
const slider = el("step");
const names = ["jkopt", "Plain PDHG", "Average PDHG", "Halpern"];
const colors = ["#007768", "#d65322", "#345ccc", "#984aaa"];
let costs,
  target,
  paths,
  limit,
  timer,
  zoom = false;

const rows = names.map((name, i) => {
  const row = el("metrics").insertRow();
  row.insertCell().innerHTML = `<label style="color:${colors[i]}"><input type="checkbox" checked style="accent-color:${colors[i]}">${name}</label>`;
  for (let j = 0; j < 4; j++) row.insertCell();
  row.querySelector("input").onchange = draw;
  return row;
});

const line = (x, y, u, v, stroke = "#e0e7e5", extra = "") =>
  `<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${stroke}" ${extra}/>`;
const text = (x, y, value, anchor = "middle") =>
  `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="#506663">${value}</text>`;
const path = (points, color, width = 2) =>
  `<polyline points="${points.join(" ")}" fill="none" stroke="${color}" stroke-width="${width}" stroke-linejoin="round"/>`;
const dot = ([x, y], color) =>
  `<circle cx="${x}" cy="${y}" r="4.5" fill="${color}" stroke="white" stroke-width="1.5"/>`;
const clip = (id, x, y, w, h) =>
  `<defs><clipPath id="${id}"><rect x="${x}" y="${y}" width="${w}" height="${h}"/></clipPath></defs><g clip-path="url(#${id})">`;

function draw() {
  const k = Number(slider.value);
  const span = zoom ? 12 : 60;
  const left = zoom ? target[0] - 6 : 0;
  const bottom = zoom ? target[1] - 6 : 0;
  const mix = ([x, y]) => [
    46 + (398 * (x - left)) / span,
    420 - (398 * (y - bottom)) / span,
  ];
  const time = (i) => 50 + (440 * i) / limit;
  const distance = ([x, y], i) => [
    time(i),
    18 +
      (160 / 7) *
        (2 -
          Math.log10(Math.max(1e-5, Math.hypot(x - target[0], y - target[1])))),
  ];
  let plane =
    text(46, 14, "B · batches", "start") + text(444, 458, "A · batches", "end");
  let chart = text(490, 216, "Step", "end");
  for (let i = 0; i <= 6; i++) {
    const a = left + (span * i) / 6,
      b = bottom + (span * i) / 6;
    const [x, y] = mix([a, b]);
    plane +=
      line(x, 22, x, 420) +
      line(46, y, 444, y) +
      text(x, 438, a) +
      text(37, y + 4, b, "end");
  }
  for (let i = 0; i <= 5; i++) {
    const j = Math.round((limit * i) / 5);
    chart += text(time(j), 197, j);
  }
  for (let i = 0; i <= 7; i++) {
    const y = 18 + (i * 160) / 7;
    const label = i <= 5 ? 10 ** (2 - i) : "1e−" + (i - 2);
    chart += line(50, y, 490, y) + text(42, y + 4, label, "end");
  }
  const [u, v] = mix(target);
  const iso = (x) =>
    mix([x, (profit(target, costs) - costs[0] * x) / costs[1]]);
  plane +=
    clip("mix", 40, 16, 410, 410) +
    `<polygon points="${polygon.map(mix).join(" ")}" fill="#c5e1d7" fill-opacity=".52" stroke="#719e90" stroke-width="1.5"/>` +
    line(
      ...iso(left),
      ...iso(left + span),
      "#344b49",
      'stroke-dasharray="5 4"',
    );
  chart += line(time(k), 14, time(k), 182, "#607572", 'stroke-dasharray="3 3"');
  chart += clip("errors", 44, 10, 452, 174);
  for (let i = paths.length - 1; i >= 0; i--) {
    const points = paths[i],
      n = Math.min(k, points.length - 1);
    const p = points[n],
      row = rows[i],
      excess = violation(p);
    const values = [
      ...p.map((t) => t.toFixed(2)),
      "$" + profit(p, costs).toFixed(2),
      excess.toFixed(3),
    ];
    values.forEach((value, j) => (row.cells[j + 1].textContent = value));
    row.cells[4].style.color = excess >= 0.0005 ? "#aa3b0d" : "";
    if (!row.querySelector("input").checked) continue;
    const color = colors[i],
      width = i === 0 ? 2.8 : 1.9;
    plane +=
      path(points.slice(0, n + 1).map(mix), color, width) + dot(mix(p), color);
    chart +=
      path(points.map(distance), color, width) + dot(distance(p, n), color);
  }
  plane += `<path d="M${u} ${v - 7}l7 7-7 7-7-7Z" stroke="#162b30" stroke-width="2" fill="none"/></g>`;
  el("plane").innerHTML = plane;
  el("chart").innerHTML = chart + "</g>";
  el("report").textContent = `Step ${k} / ${limit}`;
  el("play").textContent = timer ? "Pause" : k === limit ? "Replay" : "Play";
  el("back").disabled = k === 0;
  el("next").disabled = k === limit;
}

function stop() {
  clearInterval(timer);
  timer = null;
}
function seek(k) {
  stop();
  slider.value = k;
  draw();
}
slider.oninput = () => seek(slider.value);
el("back").onclick = () => seek(+slider.value - 1);
el("next").onclick = () => seek(+slider.value + 1);
el("zoom").onclick = () => {
  zoom = !zoom;
  el("zoom").textContent = zoom ? "Show full mix" : "Zoom to optimum";
  draw();
};
el("play").onclick = () => {
  if (timer) return seek(slider.value);
  if (+slider.value === limit) slider.value = 0;
  timer = setInterval(
    () => {
      slider.stepUp();
      if (+slider.value === limit) stop();
      draw();
    },
    Math.max(32, 8000 / limit),
  );
  draw();
};

async function run() {
  stop();
  for (const control of document.querySelectorAll("input,button,select"))
    control.disabled = true;
  costs = scenarios[el("scenario").selectedIndex];
  target = optimum(costs);
  const data = await solve(prepare, costs);
  paths = data.paths;
  const { iterations, restarts, tolerance } = data.result;
  limit = paths[1].length - 1;
  slider.max = limit;
  el("target").textContent =
    `◇ Optimal mix · ${target[0]} A + ${target[1]} B · $${profit(target, costs)} profit`;
  el("status").textContent =
    `jkopt stopped at step ${iterations} with ${restarts} restarts (tolerance ${tolerance}). Its marker stays at the final point during later steps.`;
  for (const control of document.querySelectorAll("input,button,select"))
    control.disabled = false;
  seek(limit);
}
el("scenario").onchange = () =>
  run().catch((e) => (el("error").textContent = e.message));
await init();
await run();
