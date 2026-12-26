import test from 'node:test';
import assert from 'node:assert/strict';
import { buildPeptide } from '../js/chem/peptide.js';
import { PeptideSimulation, HydrogenBondTracker, buildPositions, bestRotation, ramachandranEnergy, isHelical } from '../js/sim/peptideSim.js';
import { mulberry32 } from '../js/chem/orbitals.js';
import { alphaHelixStructure as alphaHelixDemo } from '../js/demos/proteins.js';

const near = (a, b, tolerance, message) => assert.ok(Math.abs(a - b) <= tolerance, `${message ?? ''} ${a} ≉ ${b} ± ${tolerance}`);
const N = alphaHelixDemo.residues, HALF = alphaHelixDemo.halfExtents;
const native = bonds => bonds.filter(b => b.donorResidue - b.acceptorResidue === 4).length;

test('fast builder gives the same atoms as buildPeptide', () => {
  const random = mulberry32(3);
  const phi = Array.from({ length: N }, () => -180 + 360 * random()), psi = Array.from({ length: N }, () => -180 + 360 * random());
  const ref = buildPeptide(N, { phi, psi }).atoms;
  const out = buildPositions(N, phi, psi, new Float64Array(3 * ref.length));
  ref.forEach((a, k) => a.position.forEach((v, j) => near(out[3 * k + j], v, 1e-9)));
});

test('bestRotation recovers a rotation', () => {
  const random = mulberry32(5);
  const points = Array.from({ length: 12 }, () => [random() * 4, random() * 4, random() * 4]);
  const c = Math.cos(0.7), s = Math.sin(0.7);
  const rotated = points.map(([x, y, z]) => [c * x - s * z + 1, y - 2, s * x + c * z + 3]); // about y, then shifted
  const M = bestRotation(points, rotated);
  const expected = [[c, 0, -s], [0, 1, 0], [s, 0, c]];
  M.forEach((row, i) => row.forEach((v, j) => near(v, expected[i][j], 1e-9)));
});

test('Ramachandran term: helix and β regions low, forbidden region high', () => {
  const alpha = ramachandranEnergy(-63, -43), beta = ramachandranEnergy(-120, 130), forbidden = ramachandranEnergy(60, -120);
  near(alpha, beta, 1, 'α and β wells about equally deep');
  assert.ok(forbidden - alpha > 15, `forbidden region ${forbidden - alpha} kJ/mol above α`);
  assert.ok(isHelical(-57, -47) && !isHelical(-120, 130));
});

test('ideal helix: seven strong i → i + 4 bonds, no clashes, inside the chamber', () => {
  const sim = new PeptideSimulation(N, HALF, mulberry32(1));
  const strong = sim.contacts().filter(c => c.strength > 0.9);
  assert.equal(strong.length, N - 4);
  assert.equal(native(strong), N - 4);
  assert.equal(sim.helicity, 1);
  for (const p of sim.positions) p.forEach((v, k) => assert.ok(Math.abs(v) < HALF[k] - 0.5, `atom at ${p} in the wall zone`));
  // the helix axis lies along x: the chain is much longer in x than across
  const xs = sim.positions.map(p => p[0]), ys = sim.positions.map(p => p[1]);
  assert.ok(Math.max(...xs) - Math.min(...xs) > 2 * (Math.max(...ys) - Math.min(...ys)));
});

test('cold: the helix holds; very hot: it unfolds; reset brings it back', () => {
  const cold = new PeptideSimulation(N, HALF, mulberry32(2));
  cold.temperature = 50;
  const coldTracker = new HydrogenBondTracker();
  for (let f = 0; f < 60; f++) cold.run(300);
  assert.equal(native(coldTracker.update(cold.contacts())), N - 4);

  const hot = new PeptideSimulation(N, HALF, mulberry32(2));
  hot.temperature = 600;
  const hotTracker = new HydrogenBondTracker();
  let bonds = 0, helicity = 0;
  for (let f = 0; f < 400; f++) {
    hot.run(300);
    if (f >= 300) { bonds += native(hotTracker.update(hot.contacts())); helicity += hot.helicity; }
  }
  assert.ok(bonds / 100 < 1.5, `average native bonds at 600 K: ${bonds / 100}`);
  assert.ok(helicity / 100 < 0.5, `average helicity at 600 K: ${helicity / 100}`);

  hot.reset();
  assert.equal(native(hot.contacts().filter(c => c.strength > 0.9)), N - 4);
});

test('the chain stays centred and does not drift or leave the chamber', () => {
  const sim = new PeptideSimulation(N, HALF, mulberry32(4));
  sim.temperature = 500;
  for (let f = 0; f < 150; f++) sim.run(300);
  const c = [0, 1, 2].map(k => sim.positions.reduce((s, p) => s + p[k], 0) / sim.count);
  c.forEach(v => near(v, 0, 1e-9));
  for (const p of sim.positions) p.forEach((v, k) => assert.ok(Math.abs(v) < HALF[k], `atom at ${p} outside`));
});

test('tracker: forms above 0.5, holds down to 0.15', () => {
  const tracker = new HydrogenBondTracker();
  const contact = strength => [{ hydrogen: 1, acceptor: 2, strength }];
  assert.equal(tracker.update(contact(0.4)).length, 0);
  assert.equal(tracker.update(contact(0.6)).length, 1);
  assert.equal(tracker.update(contact(0.2)).length, 1);
  assert.equal(tracker.update(contact(0.1)).length, 0);
  assert.equal(tracker.update(contact(0.3)).length, 0);
});
