import test from 'node:test';
import assert from 'node:assert/strict';
import { SheetSimulation, sheetTopology, isExtended } from '../js/sim/sheetSim.js';
import { HydrogenBondTracker } from '../js/sim/peptideSim.js';
import { mulberry32 } from '../js/chem/orbitals.js';
import { parallelSheetStructure, antiparallelSheetStructure } from '../js/demos/proteins.js';

const STRUCTURES = { parallel: parallelSheetStructure, antiparallel: antiparallelSheetStructure };
const built = {}; // building refines the strand positions: do it once per kind
const sheet = kind => (built[kind] ??= new SheetSimulation(STRUCTURES[kind], mulberry32(1)));
const fresh = (kind, seed) => new SheetSimulation(STRUCTURES[kind], mulberry32(seed));
const atomsOf = sim => sim.topology.atoms;
const where = (sim, residue) => atomsOf(sim).find(a => a.residue === residue);
const nativeCount = (sim, bonds) => {
  const keys = new Set(sim.native.map(c => `${c.hydrogen}-${c.acceptor}`));
  return bonds.filter(b => keys.has(`${b.hydrogen}-${b.acceptor}`)).length;
};
/** Average number of sheet bonds over the second half of `frames` keyframes at temperature T. */
function averageBonds(kind, seed, T, frames) {
  const sim = fresh(kind, seed);
  sim.temperature = T;
  const tracker = new HydrogenBondTracker();
  let sum = 0;
  for (let f = 0; f < frames; f++) {
    sim.run(250);
    const bonds = tracker.update(sim.contacts());
    if (f >= frames / 2) sum += nativeCount(sim, bonds);
  }
  return sum / (frames / 2);
}

test('topology: strands A, B, C with residues numbered on', () => {
  const t = sheetTopology(3, 5);
  assert.equal(t.atoms.length, 3 * t.perChain);
  assert.equal(t.bonds.length, t.atoms.length - 3, 'three chains, each a tree');
  assert.deepEqual([...new Set(t.atoms.map(a => a.label))], ['A1', 'A2', 'A3', 'A4', 'A5', 'B1', 'B2', 'B3', 'B4', 'B5', 'C1', 'C2', 'C3', 'C4', 'C5']);
  assert.ok(t.atoms.every(a => a.residue === a.chain * 5 + a.local));
});

for (const kind of ['parallel', 'antiparallel']) {
  test(`ideal ${kind} sheet: strands along x side by side along y, no clashes, inside the chamber`, () => {
    const sim = sheet(kind), half = STRUCTURES[kind].halfExtents;
    for (const p of sim.positions) p.forEach((v, k) => assert.ok(Math.abs(v) < half[k] - 0.5, `atom at ${p} in the wall zone`));
    const extent = k => Math.max(...sim.positions.map(p => p[k])) - Math.min(...sim.positions.map(p => p[k]));
    assert.ok(extent(2) < 6, `flat sheet: ${extent(2)} Å thick`);
    const ca = c => atomsOf(sim).flatMap((a, k) => (a.name === 'CA' && a.chain === c ? [sim.positions[k]] : []));
    const centreY = c => ca(c).reduce((s, p) => s + p[1], 0) / 5;
    assert.ok(centreY(0) < centreY(1) && centreY(1) < centreY(2), 'strands stacked along y');
    for (let c = 0; c < 3; c++) assert.ok(Math.abs(ca(c)[4][0] - ca(c)[0][0]) > 11, 'strands run along x');
    // neighbouring strands 4.4–5.5 Å apart
    for (const c of [0, 1]) {
      const gap = centreY(c + 1) - centreY(c);
      assert.ok(gap > 4.2 && gap < 5.5, `strands ${c}–${c + 1} ${gap} Å apart`);
    }
    // the ideal sheet sits at an energy minimum: no steric or wall penalty spoils it
    assert.ok(sim.energy < -60, `energy ${sim.energy}`);
    assert.ok(sim.extended === 1 && isExtended(-120, 130) && !isExtended(-57, -47));
  });

  test(`ideal ${kind} sheet: eight strong hydrogen bonds, all between neighbouring strands`, () => {
    const sim = sheet(kind);
    assert.equal(sim.native.length, 8);
    for (const b of sim.native) {
      assert.ok(b.strength > 0.9 && b.length < 2.1 && b.angle > 150, `${b.length} Å, ${b.angle}°`);
      const a = where(sim, b.acceptorResidue), d = where(sim, b.donorResidue);
      assert.equal(Math.abs(a.chain - d.chain), 1, `${a.label} ··· ${d.label}`);
    }
  });
}

test('antiparallel: facing amino acids bond both ways; parallel: each bonds to two neighbours', () => {
  const anti = sheet('antiparallel');
  const pairs = anti.native.map(b => [where(anti, b.acceptorResidue), where(anti, b.donorResidue)]);
  for (const [a, d] of pairs) {
    assert.equal(a.local + d.local, 6, `${a.label} ··· ${d.label}: facing in a strand running the other way`);
    const reverse = pairs.some(([x, y]) => x.residue === d.residue && y.residue === a.residue);
    const terminal = a.local === 1 || d.local === 1; // the N-terminus has NH₃⁺, no amide H
    assert.ok(reverse || terminal, `${a.label} ··· ${d.label} has its partner bond`);
  }
  const par = sheet('parallel');
  for (const b of par.native) {
    const a = where(par, b.acceptorResidue), d = where(par, b.donorResidue);
    assert.equal(Math.abs(a.local - d.local), 1, `${a.label} ··· ${d.label}`);
  }
  // in a parallel sheet one amino acid reaches two residues of its neighbour: its N–H to one, its C=O to the next
  const a2 = par.native.filter(b => where(par, b.acceptorResidue).label === 'A2' || where(par, b.donorResidue).label === 'A2');
  assert.deepEqual(a2.map(b => [where(par, b.acceptorResidue).label, where(par, b.donorResidue).label]).sort(), [['A2', 'B3'], ['B1', 'A2']]);
});

test('loops: hairpins join the ends of antiparallel strands, long crossovers those of parallel ones', () => {
  const anti = sheet('antiparallel'), par = sheet('parallel');
  assert.equal(anti.links.length, 2);
  for (const link of anti.links) assert.ok(link.max < 8, `hairpin up to ${link.max} Å`);
  for (const link of par.links) assert.ok(link.max > 14, `crossover up to ${link.max} Å`);
  for (const link of [...anti.links, ...par.links]) assert.deepEqual(link.residues, [5, 1]);
});

test('Monte Carlo keeps the energy book straight: at 0 K it never goes up', () => {
  const sim = fresh('antiparallel', 3);
  sim.temperature = 0;
  let before = sim.energy;
  for (let f = 0; f < 20; f++) {
    sim.run(200);
    assert.ok(sim.energy <= before + 1e-6, `energy rose from ${before} to ${sim.energy}`);
    before = sim.energy;
  }
  assert.equal(nativeCount(sim, new HydrogenBondTracker().update(sim.contacts())), 8);
});

test('the sheet stays in place while whole; hot, it stays inside the chamber; reset brings it back', () => {
  const centre = sim => [0, 1, 2].map(k => sim.positions.reduce((s, p) => s + p[k], 0) / sim.count);
  const warm = fresh('antiparallel', 4);
  warm.temperature = 150;
  for (let f = 0; f < 100; f++) warm.run(250);
  centre(warm).forEach(v => assert.ok(Math.abs(v) < 1e-9, `drifted to ${centre(warm)}`));

  const sim = fresh('parallel', 4), half = parallelSheetStructure.halfExtents;
  sim.temperature = 600;
  for (let f = 0; f < 150; f++) sim.run(250);
  centre(sim).forEach(v => assert.ok(Math.abs(v) < 3, `far off centre: ${centre(sim)}`));
  for (const p of sim.positions) p.forEach((v, k) => assert.ok(Math.abs(v) < half[k], `atom at ${p} outside`));
  sim.reset();
  assert.equal(sim.contacts().filter(b => b.strength > 0.9).length, 8);
});

test('room temperature: the antiparallel sheet holds; very hot: both fall apart', () => {
  const room = averageBonds('antiparallel', 1, 300, 300);
  assert.ok(room > 5, `antiparallel at 300 K: ${room} of 8`);
  for (const kind of ['parallel', 'antiparallel']) {
    const hot = averageBonds(kind, 1, 600, 300);
    assert.ok(hot < 1.5, `${kind} at 600 K: ${hot} of 8`);
  }
});

test('hot: the antiparallel sheet holds better than the parallel one', () => {
  let anti = 0, par = 0;
  for (const seed of [1, 2]) {
    anti += averageBonds('antiparallel', seed, 350, 400);
    par += averageBonds('parallel', seed, 350, 400);
  }
  assert.ok(anti > par + 2, `at 350 K: antiparallel ${anti / 2}, parallel ${par / 2} of 8`);
});
