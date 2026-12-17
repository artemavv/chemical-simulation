import { test } from 'node:test';
import assert from 'node:assert/strict';
import { analyze } from '../js/chem/bonding.js';
import { buildGeometry } from '../js/chem/geometry.js';
import { mulberry32 } from '../js/chem/orbitals.js';
import { ForceField, twistEnergy, bondSwitch, BREAK_STRETCH } from '../js/sim/forcefield.js';
import { Simulation } from '../js/sim/simulation.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';

const HALF = [7, 5, 5];
const DEG = Math.PI / 180;
const close = (a, e, tol, msg = '') => assert.ok(Math.abs(a - e) <= tol, `${msg} expected ${e} ± ${tol}, got ${a}`);

function build(atoms, seed = 1) {
  const analysis = analyze(atoms);
  const geo = buildGeometry(analysis, atoms);
  const placed = atoms.map(a => ({ ...a, position: geo.positions.get(a.id) }));
  return { analysis, placed, sim: new Simulation(placed, analysis, HALF, mulberry32(seed)) };
}
const preset = id => sigmaPiDemo.presets.find(p => p.id === id).atoms.map((a, i) => ({ id: i + 1, ...a }));
const allene = [['C', -1.3, 0], ['C', 0, 0], ['C', 1.3, 0], ['H', -2, 1], ['H', -2, -1], ['H', 2, 1], ['H', 2, -1]]
  .map(([symbol, x, z], i) => ({ id: i + 1, symbol, position: [x, 0, z] }));

test('forces are the negative gradient of the energy, also for stretched and breaking bonds', () => {
  const random = mulberry32(7);
  for (const atoms of [...sigmaPiDemo.presets.map(p => preset(p.id)), allene]) {
    const { analysis, placed } = build(atoms);
    for (const spread of [0.1, 0.35, 0.9]) {
      const ff = new ForceField(placed, analysis, HALF);
      ff.masses = placed.map((_, i) => 1 + i);
      ff.setAnchors(placed.map(a => a.position));
      const x = placed.map(a => a.position.map(v => v + spread * (random() - 0.5) * 2));
      const f = x.map(() => [0, 0, 0]), scratch = x.map(() => [0, 0, 0]);
      ff.evaluate(x, f);
      // The twist force is deliberately capped when an end is almost straight; skip those layouts.
      const capped = ff.twists.some(g => g.barrier && g.quads.some(([i, j, k, l]) => {
        const sin2 = (a, b, c) => { const t = cosAt(x, a, b, c); return (1 - t * t) * dist2(x, a, b); };
        return sin2(i, j, k) < 0.03 || sin2(l, k, j) < 0.03;
      }));
      if (capped) continue;
      const h = 1e-5;
      for (let i = 0; i < x.length; i++) for (let k = 0; k < 3; k++) {
        const keep = x[i][k];
        x[i][k] = keep + h; const up = ff.evaluate(x, scratch);
        x[i][k] = keep - h; const down = ff.evaluate(x, scratch);
        x[i][k] = keep;
        const numeric = -(up - down) / (2 * h);
        close(f[i][k], numeric, 1e-2 + 1e-4 * Math.abs(numeric), `${atoms.map(a => a.symbol).join('')} spread ${spread} atom ${i}[${k}]`);
      }
    }
  }
});
const dist2 = (x, a, b) => x[a].reduce((s, v, k) => s + (v - x[b][k]) ** 2, 0);
function cosAt(x, a, b, c) {
  const u = x[a].map((v, k) => v - x[b][k]), w = x[c].map((v, k) => v - x[b][k]);
  return u.reduce((s, v, k) => s + v * w[k], 0) / Math.sqrt(dist2(x, a, b) * dist2(x, c, b));
}

test('at 0 K lone pairs squeeze the angles: CH₄ 109.5°, NH₃ 107°, H₂O 104.5°', () => {
  for (const [id, angle] of [['ch4', 109.47], ['nh3', 107], ['h2o', 104.5]]) {
    const { sim } = build(preset(id));
    sim.advance(1500);
    for (const a of sim.angles()) close(a.value, angle, 0.2, id);
    assert.ok(sim.kineticTemperature() < 1, `${id} comes to rest`);
  }
});

test('molecules at 0 K keep their bond lengths and shapes', () => {
  for (const p of sigmaPiDemo.presets) {
    const { sim } = build(preset(p.id));
    sim.advance(1000);
    for (const b of sim.field.bonds) close(b.r, b.r0, 0.01, p.id);
    for (const g of sim.twists) close(sim.twistOf(g), 0, 0.02, `${p.id} twist`);
  }
});

test('the thermostat reaches the chosen temperature', () => {
  for (const id of ['h2o', 'c2h6']) {
    const { sim } = build(preset(id), 3);
    sim.temperature = 500;
    sim.tumble = true;
    sim.advance(1000);
    let sum = 0;
    const n = 4000;
    for (let k = 0; k < n; k++) { sim.advance(5); sum += sim.kineticTemperature(); }
    close(sum / n, 500, 50, id);
  }
});

test('without tumbling, a hot molecule keeps vibrating but does not rotate', () => {
  const { sim } = build(preset('h2o'), 5);
  sim.temperature = 1000;
  for (let k = 0; k < 200; k++) {
    sim.advance(5);
    const c = [0, 0, 0], vc = [0, 0, 0];
    const M = sim.masses.reduce((s, m) => s + m, 0);
    sim.x.forEach((x, i) => x.forEach((v, k2) => { c[k2] += (v * sim.masses[i]) / M; vc[k2] += (sim.v[i][k2] * sim.masses[i]) / M; }));
    let Ly = 0;
    sim.x.forEach((x, i) => { Ly += sim.masses[i] * ((x[2] - c[2]) * (sim.v[i][0] - vc[0]) - (x[0] - c[0]) * (sim.v[i][2] - vc[2])); });
    assert.ok(Math.abs(Ly) < 1.5, `angular momentum ${Ly}`);
  }
  assert.ok(sim.kineticTemperature() > 50);
});

test('weak bonds break before strong ones; N₂ survives where F₂ falls apart', () => {
  const brokenAfter = (id, T, fs) => {
    let count = 0;
    for (let seed = 1; seed <= 6; seed++) {
      const { sim } = build(preset(id), seed);
      sim.temperature = T;
      for (let t = 0; t < fs && !sim.broken.some(Boolean); t += 50) sim.advance(50);
      if (sim.broken.some(Boolean)) count++;
    }
    return count;
  };
  assert.equal(brokenAfter('f2', 300, 4000), 0, 'F₂ is stable at room temperature');
  assert.equal(brokenAfter('f2', 8000, 8000), 6, 'F₂ falls apart at 8000 K');
  assert.equal(brokenAfter('n2', 8000, 8000), 0, 'N₂ holds at 8000 K');
});

test('fragments stay in the chamber', () => {
  const { sim } = build(preset('ch4'), 11);
  sim.temperature = 10000;
  for (let k = 0; k < 400; k++) {
    sim.advance(50);
    for (const p of sim.x) p.forEach((v, i) => assert.ok(Number.isFinite(v) && Math.abs(v) < HALF[i] + 2));
  }
});

test('bond switch falls smoothly from 1 to 0', () => {
  assert.deepEqual(bondSwitch(0), [1, 0]);
  assert.deepEqual(bondSwitch(BREAK_STRETCH), [0, 0]);
  close(bondSwitch(0.875)[0], 0.5, 1e-9);
});

test('twisting: C=C costs its whole π bond at 90°, C–C almost nothing', () => {
  const [ethene] = build(preset('c2h4')).sim.twists, [ethane] = build(preset('c2h6')).sim.twists;
  assert.ok(ethene.pi && !ethane.pi);
  close(twistEnergy(ethene, 90 * DEG), 614 - 348, 1e-9);
  close(twistEnergy(ethane, 60 * DEG), 12, 1e-9);
  for (const id of ['n2', 'co2', 'c2h2', 'ch2o', 'h2o']) assert.equal(build(preset(id)).sim.twists.length, 0, id);
});

test('setTwist turns one half rigidly; a released C=C springs back, past 90° it flips over', () => {
  for (const [start, end] of [[60, 0], [-70, 0], [120, 180]]) {
    const { sim } = build(preset('c2h4'));
    const [g] = sim.twists;
    sim.setTwist(g, start * DEG);
    close(sim.twistOf(g) / DEG, start, 1e-6);
    for (const b of sim.field.bonds) close(b.r, b.r0, 1e-9);
    sim.advance(2500);
    close(Math.abs(sim.twistOf(g)) / DEG, end, 2, `from ${start}°`);
  }
});

test('a released C–C bond settles into the nearest staggered arrangement', () => {
  for (const [start, end] of [[40, 0], [80, 120]]) {
    const { sim } = build(preset('c2h6'));
    const [g] = sim.twists;
    sim.setTwist(g, start * DEG);
    sim.advance(3000);
    close(sim.twistOf(g) / DEG, end, 2, `from ${start}°`);
  }
});

test('allene: the twist axis runs through the linear carbon and its ends stay perpendicular', () => {
  const { sim } = build(allene);
  const [g] = sim.twists;
  assert.equal(sim.twists.length, 1);
  assert.equal(g.path.length, 3);
  close(Math.abs(Math.cos(g.reference[0])), 0, 1e-6, 'perpendicular at rest');
  sim.setTwist(g, 50 * DEG);
  sim.advance(2500);
  close(sim.twistOf(g) / DEG, 0, 2);
});
