import { test } from 'node:test';
import assert from 'node:assert/strict';
import { analyze } from '../js/chem/bonding.js';
import { buildGeometry, IDEAL_ANGLE } from '../js/chem/geometry.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';
import { sub, dot, cross, normalize, distance, angleDeg } from '../js/chem/vec.js';

const fromPreset = id => sigmaPiDemo.presets.find(p => p.id === id).atoms.map((a, i) => ({ id: i + 1, ...a }));
const close = (actual, expected, tol, msg = '') =>
  assert.ok(Math.abs(actual - expected) <= tol, `${msg} expected ${expected} ± ${tol}, got ${actual}`);

function build(id) {
  const atoms = fromPreset(id);
  const analysis = analyze(atoms);
  const geo = buildGeometry(analysis, atoms);
  const ids = sym => atoms.filter(a => a.symbol === sym).map(a => a.id);
  const pos = i => geo.positions.get(i);
  const angle = (a, center, b) => angleDeg(sub(pos(a), pos(center)), sub(pos(b), pos(center)));
  return { atoms, analysis, geo, ids, pos, angle };
}

/** Signed-free dihedral angle a-b-c-d in degrees (0..180). */
function dihedral(p0, p1, p2, p3) {
  const b1 = sub(p1, p0), b2 = sub(p2, p1), b3 = sub(p3, p2);
  return angleDeg(cross(b1, b2), cross(b2, b3));
}

test('every preset gets a position for every atom, with ideal bond lengths', () => {
  for (const preset of sigmaPiDemo.presets) {
    const atoms = fromPreset(preset.id);
    const analysis = analyze(atoms);
    const { positions } = buildGeometry(analysis, atoms);
    assert.equal(positions.size, atoms.length, preset.id);
    for (const b of analysis.bonds) close(distance(positions.get(b.a), positions.get(b.b)), b.length, 1e-9, `${preset.id} bond`);
  }
});

test('molecule keeps the centroid of the placement', () => {
  const { atoms, geo } = build('c2h4');
  for (let k = 0; k < 3; k++) {
    const before = atoms.reduce((s, a) => s + a.position[k], 0) / atoms.length;
    const after = [...geo.positions.values()].reduce((s, p) => s + p[k], 0) / atoms.length;
    close(after, before, 1e-9);
  }
});

test('CH4 is tetrahedral', () => {
  const { ids, angle } = build('ch4');
  const [c] = ids('C');
  const hs = ids('H');
  for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) close(angle(hs[i], c, hs[j]), IDEAL_ANGLE.sp3, 1e-6);
});

test('H2O and NH3 use tetrahedral (VSEPR-ideal) angles', () => {
  const w = build('h2o');
  close(w.angle(w.ids('H')[0], w.ids('O')[0], w.ids('H')[1]), IDEAL_ANGLE.sp3, 1e-6);
  const a = build('nh3');
  const [n] = a.ids('N');
  const hs = a.ids('H');
  close(a.angle(hs[0], n, hs[1]), IDEAL_ANGLE.sp3, 1e-6);
  close(a.angle(hs[1], n, hs[2]), IDEAL_ANGLE.sp3, 1e-6);
});

test('ethene is planar, 120° angles, π orbitals parallel and perpendicular to the plane', () => {
  const { ids, pos, angle, geo } = build('c2h4');
  const [c1, c2] = ids('C');
  const hs = ids('H');
  const normal = normalize(cross(sub(pos(c2), pos(c1)), sub(pos(hs[0]), pos(c1))));
  for (const h of hs) close(dot(sub(pos(h), pos(c1)), normal), 0, 1e-9, 'planar');
  for (const c of [c1, c2]) {
    const own = hs.filter(h => geo.positions && distance(pos(h), pos(c)) < 1.2);
    assert.equal(own.length, 2);
    close(angle(own[0], c, own[1]), 120, 1e-6);
    close(angle(own[0], c, c === c1 ? c2 : c1), 120, 1e-6);
  }
  const p1 = geo.frames.get(c1).pi[0].dir;
  const p2 = geo.frames.get(c2).pi[0].dir;
  close(Math.abs(dot(p1, p2)), 1, 1e-9, 'parallel π');
  close(Math.abs(dot(p1, normal)), 1, 1e-9, 'π ⟂ plane');
});

test('ethane is staggered', () => {
  const { ids, pos } = build('c2h6');
  const [c1, c2] = ids('C');
  const h1 = ids('H').filter(h => distance(pos(h), pos(c1)) < 1.2);
  const h2 = ids('H').filter(h => distance(pos(h), pos(c2)) < 1.2);
  const dihedrals = h2.map(h => dihedral(pos(h1[0]), pos(c1), pos(c2), pos(h))).sort((a, b) => a - b);
  close(dihedrals[0], 60, 1e-6);
  close(dihedrals[1], 60, 1e-6);
  close(dihedrals[2], 180, 1e-6);
});

test('ethyne, HCN and CO2 are linear', () => {
  for (const id of ['c2h2', 'hcn', 'co2']) {
    const { atoms, pos, analysis } = build(id);
    for (const a of atoms) {
      const nb = analysis.atoms.get(a.id).neighbors;
      if (nb.length === 2) close(angleDeg(sub(pos(nb[0]), pos(a.id)), sub(pos(nb[1]), pos(a.id))), 180, 1e-6, id);
    }
  }
});

test('N2: both π orbital pairs line up, perpendicular to the bond', () => {
  const { pos, geo } = build('n2');
  const axis = normalize(sub(pos(2), pos(1)));
  const a = geo.frames.get(1).pi, b = geo.frames.get(2).pi;
  assert.equal(a.length, 2);
  assert.equal(b.length, 2);
  for (let k = 0; k < 2; k++) {
    close(Math.abs(dot(a[k].dir, b[k].dir)), 1, 1e-9);
    close(dot(a[k].dir, axis), 0, 1e-9);
  }
  close(dot(a[0].dir, a[1].dir), 0, 1e-9);
});

test('CO2: the two π bonds are perpendicular to each other', () => {
  const { ids, geo } = build('co2');
  const [c] = ids('C');
  const pis = geo.frames.get(c).pi;
  assert.equal(pis.length, 2);
  assert.notEqual(pis[0].neighborId, pis[1].neighborId);
  close(dot(pis[0].dir, pis[1].dir), 0, 1e-9);
  for (const o of ids('O')) {
    const own = geo.frames.get(o).pi[0];
    const partner = pis.find(p => p.neighborId === o);
    close(Math.abs(dot(own.dir, partner.dir)), 1, 1e-9);
  }
});

test('frames list bonds, lone pairs and π orbitals consistently', () => {
  for (const preset of sigmaPiDemo.presets) {
    const atoms = fromPreset(preset.id);
    const analysis = analyze(atoms);
    const { frames } = buildGeometry(analysis, atoms);
    for (const a of atoms) {
      const info = analysis.atoms.get(a.id);
      const f = frames.get(a.id);
      const count = kind => f.domains.filter(d => d.kind === kind).length;
      assert.equal(count('bond'), info.sigma, `${preset.id} ${a.symbol} σ`);
      assert.equal(count('lone'), info.lonePairs, `${preset.id} ${a.symbol} lone pairs`);
      assert.equal(f.pi.length, info.pi, `${preset.id} ${a.symbol} π`);
      assert.deepEqual(f.domains.filter(d => d.kind === 'bond').map(d => d.neighborId).sort(), [...info.neighbors].sort());
    }
  }
});

test('random layouts: analysis and geometry stay consistent', () => {
  let seed = 7;
  const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const symbols = ['C', 'N', 'O', 'H', 'F', 'Cl', 'He'];
  for (let t = 0; t < 150; t++) {
    const count = 2 + Math.floor(rnd() * 11);
    const atoms = Array.from({ length: count }, (_, i) => ({
      id: i + 1, symbol: symbols[Math.floor(rnd() * symbols.length)], position: [rnd() * 10 - 5, 0, rnd() * 8 - 4],
    }));
    const analysis = analyze(atoms);
    const { positions, frames } = buildGeometry(analysis, atoms);
    assert.equal(positions.size, count);
    for (const b of analysis.bonds) close(distance(positions.get(b.a), positions.get(b.b)), b.length, 1e-6, `layout ${t}`);
    for (const a of atoms) {
      const info = analysis.atoms.get(a.id);
      assert.ok(Number.isInteger(info.lonePairs) && info.lonePairs >= 0, `layout ${t}: lone pairs`);
      const f = frames.get(a.id);
      assert.equal(f.domains.filter(d => d.kind === 'bond').length, info.sigma, `layout ${t}: ${a.symbol} σ domains`);
      assert.equal(f.pi.length, info.pi, `layout ${t}: ${a.symbol} π`);
      for (const p of positions.get(a.id)) assert.ok(Number.isFinite(p));
    }
  }
});
