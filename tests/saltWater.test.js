import test from 'node:test';
import assert from 'node:assert/strict';
import { IONS, SALTS, WATER, getSalt } from '../js/data/salts.js';
import { SaltWaterSimulation } from '../js/sim/saltWater.js';
import { analyseSolution, shellOf } from '../js/chem/hydration.js';
import { dissolvingDemo } from '../js/demos/dissolving.js';
import { mulberry32 } from '../js/chem/orbitals.js';

const HALF = dissolvingDemo.halfExtents;
const near = (a, b, tolerance, message) => assert.ok(Math.abs(a - b) <= tolerance, `${message ?? ''} ${a} ≉ ${b} ± ${tolerance}`);
const distance = (x, p, q) => Math.hypot(x[p] - x[q], x[p + 1] - x[q + 1], x[p + 2] - x[q + 2]);

function solution(id, { seed = 1, temperature = 300, half = HALF } = {}) {
  const sim = new SaltWaterSimulation(getSalt(id), half, mulberry32(seed));
  sim.temperature = temperature;
  sim.settle();
  return sim;
}

test('crystals are neutral, compact and have sensible ion distances', () => {
  for (const c of dissolvingDemo.compounds) {
    const { ions, contact, cation, anion } = getSalt(c.id);
    assert.equal(ions.reduce((s, i) => s + IONS[i.id].charge, 0), 0, c.id);
    assert.deepEqual([...new Set(ions.map(i => i.id))].sort(), [cation, anion].sort());
    ions.forEach((a, i) => {
      const others = ions.filter((_, j) => j !== i).map(b => [Math.hypot(...a.position.map((v, k) => v - b.position[k])), b]);
      const [d, nearest] = others.sort((p, q) => p[0] - q[0])[0];
      assert.ok(d > 2.5 && d < contact, `${c.id}: ${d}`);
      assert.ok(IONS[a.id].charge * IONS[nearest.id].charge < 0, 'the nearest neighbour has the opposite charge');
    });
    const flat = Float64Array.from(ions.flatMap(i => i.position));
    assert.equal(analyseSolution(getSalt(c.id), flat, 0).crystal, ions.length, `${c.id} is one piece`);
  }
});

test('forces are the gradient of the energy', () => {
  const sim = solution('CaCl2', { half: [6, 5.5, 5.5] });
  sim.evaluate();
  const forces = Float64Array.from(sim.forces), h = 1e-5, first = 9 * sim.waterCount;
  for (const k of [0, 4, 8, 9, 13, first - 1, first, first + 4, first + 8]) {
    const at = d => { sim.sites[k] += d; const e = sim.evaluate(); sim.sites[k] -= d; return e; };
    near((at(-h) - at(h)) / (2 * h), forces[k], 1e-2 + 1e-4 * Math.abs(forces[k]), `site ${k}`);
  }
});

test('energy is conserved without friction, and water stays rigid', () => {
  const sim = solution('NaCl');
  sim.friction = 0;
  sim.advance(4);
  const start = sim.potential + sim.kineticEnergy();
  sim.advance(2000);
  near(sim.potential + sim.kineticEnergy(), start, 10, 'energy'); // kinetic energy ≈ 1470
  for (let m = 0; m < sim.waterCount; m++) near(distance(sim.sites, 9 * m, 9 * m + 3), WATER.bondLength, 1e-6);
});

test('settling leaves the crystal untouched; the chamber holds the atoms and the temperature', () => {
  const sim = solution('KCl');
  assert.deepEqual([...sim.ionPosition], getSalt('KCl').ions.flatMap(i => i.position));
  assert.equal(sim.time, 0);
  let sum = 0;
  for (let k = 0; k < 40; k++) { sim.advance(100); sum += sim.kineticTemperature() / 40; }
  near(sum, 300, 15, 'temperature');
  for (let k = 0; k < sim.sites.length; k++) assert.ok(Math.abs(sim.sites[k]) < HALF[k % 3] + 0.5);
});

test('table salt dissolves into hydrated ions; silver chloride does not', () => {
  const salt = solution('NaCl', { seed: 2 }), silver = solution('AgCl', { temperature: 370 });
  salt.advance(40000);
  silver.advance(15000);
  const after = analyseSolution(SALTS.NaCl, salt.sites, salt.waterCount);
  assert.ok(after.free >= 12, `${after.free} of 18 ions free`);
  assert.ok(after.hydration.Na > 4.5 && after.hydration.Na < 7, `Na⁺ ${after.hydration.Na}`);
  assert.ok(after.hydration.Cl > 5 && after.hydration.Cl < 9, `Cl⁻ ${after.hydration.Cl}`);
  assert.equal(analyseSolution(SALTS.AgCl, silver.sites, silver.waterCount).crystal, 18);

  // O faces Na⁺, H faces Cl⁻.
  after.ions.forEach((ion, j) => {
    if (ion.state !== 'free') return;
    const p = 9 * salt.waterCount + 3 * j, shell = shellOf(SALTS.NaCl, salt.sites, salt.waterCount, j);
    assert.equal(shell.reduce((s, v) => s + v, 0), ion.water);
    let oxygenFirst = 0;
    shell.forEach((on, m) => {
      if (on) oxygenFirst += distance(salt.sites, 9 * m, p) < Math.min(distance(salt.sites, 9 * m + 3, p), distance(salt.sites, 9 * m + 6, p));
    });
    if (ion.id === 'Na') assert.ok(oxygenFirst >= 0.8 * ion.water);
    else assert.ok(oxygenFirst <= 0.4 * ion.water);
  });
});

test('analysis tells free ions, pairs and larger pieces apart', () => {
  const salt = { contact: 3.6, ions: ['Na', 'Cl', 'Na', 'Cl', 'Na', 'Cl'].map(id => ({ id })) };
  const x = [0, 2.8, 5.6, 20, 40, 42.8];
  const a = analyseSolution(salt, x.flatMap(v => [v, 0, 0]), 0);
  assert.deepEqual(a.ions.map(i => i.state), ['crystal', 'crystal', 'crystal', 'free', 'pair', 'pair']);
  assert.deepEqual([a.crystal, a.pair, a.free], [3, 2, 1]);
});
