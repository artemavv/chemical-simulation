import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  BOHR, radial, subshells, slaterZeff, hundOccupancy, atomicOrbitals, psi, sampleOrbital,
} from '../js/chem/orbitals.js';
import { ELEMENTS, getElement } from '../js/data/elements.js';

const close = (actual, expected, tol, msg) =>
  assert.ok(Math.abs(actual - expected) <= tol, `${msg ?? ''} expected ${expected} ± ${tol}, got ${actual}`);

test('radial functions are normalized: ∫ r² R² dr = 1', () => {
  for (const [n, l] of [[1, 0], [2, 0], [2, 1], [3, 0], [3, 1]]) {
    const zeff = 2.3;
    const rMax = (40 * n * n * BOHR) / zeff;
    const steps = 20000;
    const dr = rMax / steps;
    let sum = 0;
    for (let i = 1; i <= steps; i++) {
      const r = (i - 0.5) * dr;
      sum += r * r * radial(n, l, zeff, r) ** 2 * dr;
    }
    close(sum, 1, 1e-4, `n=${n} l=${l}`);
  }
});

test('radial functions are positive at large r (hybrid sign convention)', () => {
  for (const [n, l] of [[1, 0], [2, 0], [2, 1], [3, 0], [3, 1]]) {
    assert.ok(radial(n, l, 1, 30 * n) > 0, `n=${n} l=${l}`);
  }
});

test('ground-state configurations add up to Z and match valence data', () => {
  for (const el of Object.values(ELEMENTS)) {
    const shells = subshells(el.symbol);
    assert.equal(shells.reduce((s, x) => s + x.electrons, 0), el.Z, el.symbol);
    const valence = shells.filter(s => s.n === el.valenceShell).reduce((s, x) => s + x.electrons, 0);
    assert.equal(valence, el.valenceElectrons, el.symbol);
  }
});

test("Slater's rules give textbook effective charges", () => {
  close(slaterZeff('H', 1), 1.0, 1e-9);
  close(slaterZeff('He', 1), 1.70, 1e-9);
  close(slaterZeff('C', 2), 3.25, 1e-9);
  close(slaterZeff('C', 1), 5.70, 1e-9);
  close(slaterZeff('O', 2), 4.55, 1e-9);
  close(slaterZeff('Cl', 3), 6.10, 1e-9);
  close(slaterZeff('Cl', 2), 12.85, 1e-9);
});

test("Hund's rule occupancy of p orbitals", () => {
  assert.deepEqual(hundOccupancy(0), [0, 0, 0]);
  assert.deepEqual(hundOccupancy(2), [1, 1, 0]); // C
  assert.deepEqual(hundOccupancy(3), [1, 1, 1]); // N
  assert.deepEqual(hundOccupancy(4), [2, 1, 1]); // O
  assert.deepEqual(hundOccupancy(5), [2, 2, 1]); // F, Cl
  assert.deepEqual(hundOccupancy(6), [2, 2, 2]); // Ne
});

test('atomic orbitals: electron count, valence/core split, no p orbitals for H/He', () => {
  for (const el of Object.values(ELEMENTS)) {
    const orbs = atomicOrbitals(el.symbol);
    assert.equal(orbs.reduce((s, o) => s + o.electrons, 0), el.Z, el.symbol);
    assert.ok(orbs.every(o => o.electrons >= 0 && o.electrons <= 2));
    const valence = orbs.filter(o => o.shell === 'valence');
    assert.equal(valence.reduce((s, o) => s + o.electrons, 0), getElement(el.symbol).valenceElectrons, el.symbol);
  }
  assert.deepEqual(atomicOrbitals('H').map(o => o.id), ['1s']);
  assert.deepEqual(atomicOrbitals('C').map(o => `${o.id}:${o.electrons}`), ['1s:2', '2s:2', '2px:1', '2py:1', '2pz:0']);
  assert.equal(atomicOrbitals('Cl').filter(o => o.shell === 'core').length, 5);
});

test('1s sampling reproduces ⟨r⟩ = 1.5 a0/Z', () => {
  const orb = atomicOrbitals('H')[0];
  const { positions } = sampleOrbital(orb, 20000, 42);
  let sum = 0;
  for (let i = 0; i < positions.length; i += 3) sum += Math.hypot(positions[i], positions[i + 1], positions[i + 2]);
  close(sum / (positions.length / 3), 1.5 * BOHR, 0.02 * BOHR * 1.5 * 2);
});

test('p_z sampling has the right angular shape and phase', () => {
  const orb = atomicOrbitals('C').find(o => o.id === '2pz');
  const { positions, phases } = sampleOrbital(orb, 20000, 7);
  let z2 = 0, r2 = 0;
  for (let i = 0; i < phases.length; i++) {
    const [x, y, z] = [positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]];
    z2 += z * z;
    r2 += x * x + y * y + z * z;
    assert.equal(phases[i], Math.sign(z), 'phase follows the sign of z');
  }
  close(z2 / r2, 3 / 5, 0.02, '⟨z²⟩/⟨r²⟩');
});

test('sp hybrid concentrates density along +axis', () => {
  const sp = { n: 2, zeff: 3.25, s: Math.SQRT1_2, p: [Math.SQRT1_2, 0, 0] };
  const { positions } = sampleOrbital(sp, 10000, 3);
  let front = 0;
  for (let i = 0; i < positions.length; i += 3) if (positions[i] > 0) front++;
  assert.ok(front / (positions.length / 3) > 0.75, `front fraction ${front / (positions.length / 3)}`);
  assert.ok(Math.abs(psi(sp, 1, 0, 0)) > Math.abs(psi(sp, -1, 0, 0)));
});

test('sampling is deterministic for a given seed', () => {
  const orb = atomicOrbitals('O').find(o => o.id === '2px');
  assert.deepEqual(sampleOrbital(orb, 100, 5).positions, sampleOrbital(orb, 100, 5).positions);
});

test('enclosed sampling keeps exactly `count` points, all denser than the dropped ones', async () => {
  const { density } = await import('../js/chem/orbitals.js');
  const orb = atomicOrbitals('N').find(o => o.id === '2py');
  const full = sampleOrbital(orb, 1000, 9);
  const cut = sampleOrbital(orb, 900, 9, { enclosed: 0.9 });
  assert.equal(cut.phases.length, 900);
  const dens = p => Array.from({ length: p.phases.length }, (_, i) => density(orb, p.positions[3 * i], p.positions[3 * i + 1], p.positions[3 * i + 2]));
  const keptMin = Math.min(...dens(cut));
  const all = dens(full).sort((a, b) => b - a);
  assert.ok(keptMin >= all[899] - 1e-12);
  assert.equal(all.filter(d => d >= keptMin).length, 900);
});

test('makePsi matches psi for s, p and hybrid orbitals of every shell', async () => {
  const { makePsi } = await import('../js/chem/orbitals.js');
  const orbs = [
    ...atomicOrbitals('H'), ...atomicOrbitals('C'), ...atomicOrbitals('Cl'),
    { n: 2, zeff: 3.25, s: 0.5, p: [0.3, -0.6, 0.5196] },
    { n: 3, zeff: 6.1, s: 1 / Math.sqrt(3), p: [0, 0.8165, 0] },
  ];
  for (const orb of orbs) {
    const f = makePsi(orb);
    for (const [x, y, z] of [[0.1, 0.2, -0.3], [1, -0.5, 0.25], [-0.7, 0.9, 1.4], [0, 0, 0.05]]) {
      const a = f(x, y, z), b = psi(orb, x, y, z);
      assert.ok(Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(b)), `${orb.id ?? 'hybrid'} at ${x},${y},${z}: ${a} vs ${b}`);
    }
  }
});
