import test from 'node:test';
import assert from 'node:assert/strict';
import { MOLECULES, getMolecule } from '../js/data/molecules.js';
import { MoleculeModel, MIN_DISTANCE, atomPositions } from '../js/core/moleculeModel.js';
import { RigidSimulation, pairEnergy, randomRotation, toWorld } from '../js/sim/rigidBodies.js';
import { HydrogenBonds, ionShell, oxygensNearIons, ION_VICINITY, FORM, BREAK } from '../js/chem/hydrogenBonds.js';
import { angleDeg, distance, sub, cross, add, scale } from '../js/chem/vec.js';
import { hydrogenDemo } from '../js/demos/hydrogen.js';
import { mulberry32, slaterZeff } from '../js/chem/orbitals.js';
import { buildIntersectionMesh } from '../js/chem/orbitalMeshes.js';

const HALF = [7, 5, 5];
const near = (a, b, tolerance, message) => assert.ok(Math.abs(a - b) <= tolerance, `${message ?? ''} ${a} ≉ ${b} ± ${tolerance}`);

function chamber(species, { seed = 1, temperature = 0, at } = {}) {
  const random = mulberry32(seed);
  const model = new MoleculeModel({ halfExtents: HALF, maxMolecules: 16, random });
  species.forEach((s, k) => model.add(s, at?.[k] ?? model.findFreeSpot()));
  const sim = new RigidSimulation(() => model.molecules, HALF, random);
  sim.temperature = temperature;
  return { model, sim, random };
}

test('molecule geometry: bond lengths, angles, neutrality, centre of mass', () => {
  for (const [id, length, angle] of [['H2O', 0.9572, 104.52], ['NH3', 1.0124, 106.67]]) {
    const m = getMolecule(id);
    const [x, ...hs] = m.atoms.map(a => a.position);
    for (const h of hs) near(distance(x, h), length, 1e-9);
    for (let i = 0; i < hs.length; i++) for (let j = i + 1; j < hs.length; j++) near(angleDeg(sub(hs[i], x), sub(hs[j], x)), angle, 1e-6);
    near(m.charges.reduce((s, c) => s + c.q, 0), 0, 1e-12);
    for (let k = 0; k < 3; k++) near(m.atoms.reduce((s, a) => s + a.mass * a.position[k], 0), 0, 1e-9);
    // Lone pairs point away from the H atoms.
    for (const d of m.lonePairDirections) for (const h of hs) assert.ok(angleDeg(d, sub(h, x)) > 90);
  }
  const [a, b] = MOLECULES.H2O.lonePairDirections;
  near(angleDeg(a, b), 109.47, 1e-6);
});

test('forces and torques are the gradient of the energy', () => {
  const { model, sim, random } = chamber(['H2O', 'NH3', 'H2O'], { at: [[0, 0, 0], [2.8, 0, 0.4], [5.9, 0, 1]] }); // last one touches the wall
  const bodies = model.molecules;
  bodies[2].position = [6.5, 0.2, 1];
  const { force, torque } = sim.evaluate(bodies);
  const h = 1e-5;
  const energyAt = change => { const undo = change(); const e = sim.evaluate(bodies).energy; undo(); return e; };
  bodies.forEach((b, i) => {
    for (let k = 0; k < 3; k++) {
      const shifted = d => energyAt(() => { b.position[k] += d; return () => { b.position[k] -= d; }; });
      near((shifted(-h) - shifted(h)) / (2 * h), force[i][k], 1e-3, 'force');
      const axis = [0, 1, 2].map(r => b.rotation[3 * r + k]); // body axis k in the world
      const turned = d => energyAt(() => { const R = b.rotation; model.turn(b.id, axis, d); return () => { b.rotation = R; }; });
      near((turned(-h) - turned(h)) / (2 * h), torque[i][k], 1e-3, 'torque');
    }
  });
  assert.ok(random() < 1);
});

test('without friction the total energy and the angular momentum are conserved', () => {
  const { model, sim } = chamber(['H2O', 'NH3', 'H2O', 'H2O'], { seed: 3, temperature: 150 });
  sim.advance(3000);
  sim.friction = 0;
  const total = () => sim.evaluate(model.molecules).energy + sim.kineticEnergy();
  const start = total();
  for (let k = 0; k < 20; k++) { sim.advance(200); near(total(), start, 0.4, 'energy'); }

  const single = chamber(['H2O'], { seed: 4 });
  const [m] = single.model.molecules;
  m.spin = [1, 2, -1.5];
  single.sim.friction = 0;
  const L = () => toWorld({ position: [0, 0, 0], rotation: m.rotation }, m.spin);
  const before = L();
  single.sim.advance(2000);
  near(distance(L(), before), 0, 1e-6, 'angular momentum');
});

test('thermostat holds the temperature', () => {
  const { sim } = chamber(Array(6).fill('H2O'), { seed: 5, temperature: 300 });
  sim.advance(2000);
  let sum = 0;
  for (let k = 0; k < 600; k++) { sim.advance(50); sum += sim.kineticTemperature(); }
  near(sum / 600, 300, 25);
});

/** Lowest pair energy over several random starts, with its hydrogen bond. */
function bestPair(a, b, donor) {
  let best = null;
  for (let seed = 1; seed <= 8; seed++) {
    const { model, sim } = chamber([a, b], { seed, at: [[-1.7, 0, 0], [1.7, 0, 0]] });
    sim.advance(20000);
    const hb = new HydrogenBonds();
    hb.update(model.molecules);
    const bond = hb.bonds[0];
    const energy = pairEnergy(...model.molecules);
    if (bond && (!donor || model.get(bond.donor).species === donor) && (!best || energy < best.energy)) best = { energy, bond, model, n: hb.bonds.length };
  }
  return best;
}

test('two molecules at 0 K form one straight hydrogen bond to a lone pair, with realistic energies', () => {
  const ww = bestPair('H2O', 'H2O'), wn = bestPair('H2O', 'NH3', 'H2O'), nw = bestPair('H2O', 'NH3', 'NH3'), nn = bestPair('NH3', 'NH3');
  assert.equal(wn.bond.type, 'O–H···N');
  assert.equal(nw.bond.type, 'N–H···O');
  near(ww.energy, -28, 2);       // TIP5P: −28.4 kJ/mol
  near(wn.energy, -30, 3);
  near(nn.energy, -14, 3);
  assert.ok(wn.energy < ww.energy && ww.energy < nw.energy - 5 && nw.energy <= nn.energy + 2, 'O–H···N ≥ O–H···O > N–H donors');
  for (const { bond, model, n } of [ww, wn, nw, nn]) {
    assert.equal(n, 1);
    assert.ok(bond.angle > 155, `angle ${bond.angle}`);
    assert.ok(bond.length > 1.6 && bond.length < 2.5, `length ${bond.length}`);
    // The H atom sits in front of a lone pair of the acceptor.
    const acceptor = model.get(bond.acceptor);
    const directions = getMolecule(acceptor.species).lonePairDirections.map(d => toWorld({ position: [0, 0, 0], rotation: acceptor.rotation }, d));
    assert.ok(Math.min(...directions.map(d => angleDeg(d, sub(bond.from, bond.to)))) < 30);
  }
});

test('a hydrogen bond holds when cold and comes apart when hot', () => {
  const boundShare = temperature => {
    const { model, sim } = chamber(['H2O', 'H2O'], { seed: 6, temperature, at: [[-1.5, 0, 0], [1.5, 0, 0]] });
    const hb = new HydrogenBonds();
    sim.advance(3000);
    let bound = 0;
    for (let k = 0; k < 1000; k++) { sim.advance(100); hb.update(model.molecules); bound += hb.bonds.length > 0; }
    return bound / 1000;
  };
  const cold = boundShare(100), hot = boundShare(600);
  assert.ok(cold > 0.9, `100 K: ${cold}`);
  assert.ok(hot < 0.5, `600 K: ${hot}`);
});

/** A water molecule whose first O–H points along +x, and an acceptor O at a given H···O distance and angle. */
function linearPair(length, bend = 0) {
  const water = getMolecule('H2O');
  const [o, h] = water.atoms.map(a => a.position);
  const u = scale(sub(h, o), 1 / distance(h, o));
  const side = cross(u, [0, 1, 0]);
  const angle = (bend * Math.PI) / 180;
  const target = add(h, add(scale(u, length * Math.cos(angle)), scale(side, -length * Math.sin(angle))));
  const R = [1, 0, 0, 0, 1, 0, 0, 0, 1];
  const body = (id, position) => ({ id, species: 'H2O', position, rotation: [...R] });
  return [body(1, [0, 0, 0]), body(2, sub(target, o))];
}

test('detection: distance, angle and hysteresis', () => {
  const find = (molecules, hb = new HydrogenBonds()) => { hb.update(molecules); return hb.bonds.filter(b => b.donor === 1 && b.h === 1); };
  const [bond] = find(linearPair(1.9));
  near(bond.length, 1.9, 1e-9);
  near(bond.angle, 180, 1e-4);
  assert.equal(find(linearPair(FORM.distance + 0.1)).length, 0, 'too long');
  assert.equal(find(linearPair(1.9, 180 - FORM.angle + 5)).length, 0, 'too bent');
  const hb = new HydrogenBonds();
  find(linearPair(1.9), hb);
  assert.equal(find(linearPair(FORM.distance + 0.1), hb).length, 1, 'existing bond survives a stretch');
  const changes = hb.update(linearPair(BREAK.distance + 0.1));
  assert.equal(changes.broken.length, 1);
  assert.equal(hb.bonds.length, 0);
});

test('in a crowd every H donates once and every lone pair accepts once', () => {
  for (const seed of [1, 2, 3]) {
    const species = Array.from({ length: 12 }, (_, k) => (k % 2 ? 'H2O' : 'NH3'));
    const { model, sim } = chamber(species, { seed, temperature: 150 });
    const hb = new HydrogenBonds();
    for (let k = 0; k < 60; k++) {
      sim.advance(200);
      hb.update(model.molecules, sim.time);
      for (const m of model.molecules) {
        const { donated, accepted } = hb.countOf(m.id);
        assert.ok(donated <= getMolecule(m.species).atoms.length - 1);
        assert.ok(accepted <= getMolecule(m.species).lonePairs.length);
      }
      for (const m of model.molecules) for (const p of atomPositions(m)) p.forEach((v, i) => assert.ok(Math.abs(v) < HALF[i] + 0.3, 'inside the chamber'));
    }
    assert.ok(hb.bonds.length >= 6, `network of ${hb.bonds.length} bonds`);
  }
});

test('model: placement stays on the grid plane, apart from other molecules, and up to the maximum', () => {
  const { model } = chamber([]);
  while (!model.isFull()) {
    const spot = model.findFreeSpot();
    assert.ok(spot, `room for molecule ${model.count + 1}`);
    assert.ok(model.add(model.count % 2 ? 'H2O' : 'NH3', spot));
  }
  assert.equal(model.add('H2O', [0, 0, 0]), null);
  const check = () => model.molecules.forEach((a, i) => model.molecules.slice(i + 1).forEach(b => assert.ok(distance(a.position, b.position) >= MIN_DISTANCE - 1e-5)));
  check();
  for (const m of model.molecules) assert.equal(m.position[1], 0);
  const [m] = model.molecules;
  for (const target of [[5, 3, 2], [0, 1, 0], [50, 0, -50]]) {
    model.move(m.id, target);
    assert.equal(m.position[1], 0, 'dragging keeps the height');
    check();
  }
  model.select(m.id);
  model.clear();
  assert.equal(model.count, 0);
  assert.equal(model.selectedId, null);
});

test('a held molecule stays where it is', () => {
  const { model, sim } = chamber(['H2O', 'H2O', 'H2O'], { seed: 2, temperature: 400 });
  const [m] = model.molecules;
  const before = [...m.position];
  sim.heldId = m.id;
  sim.advance(2000);
  assert.deepEqual(m.position, before);
});

test('random rotations are proper rotation matrices', () => {
  const random = mulberry32(9);
  for (let k = 0; k < 20; k++) {
    const R = randomRotation(random);
    const rows = [R.slice(0, 3), R.slice(3, 6), R.slice(6, 9)];
    near(distance(cross(rows[0], rows[1]), rows[2]), 0, 1e-9);
  }
});

test('the orbital overlap in a hydrogen bond is a small closed volume between the atoms', () => {
  const lone = { n: 2, zeff: slaterZeff('O', 2), s: 0.5, p: [0, 0, Math.sqrt(3) / 2] };
  const h = { n: 1, zeff: 1, s: 1, p: [0, 0, 0] };
  const mesh = buildIntersectionMesh(lone, [0, 0, 0], 0.9, h, [0, 0, 1.75], 0.6);
  const z = Array.from(mesh.positions).filter((_, k) => k % 3 === 2);
  assert.ok(Math.min(...z) > 0.5 && Math.max(...z) < 1.6, `${Math.min(...z)} … ${Math.max(...z)}`);
  const edges = new Map();
  for (let t = 0; t < mesh.indices.length; t += 3)
    for (let k = 0; k < 3; k++) {
      const [p, q] = [mesh.indices[t + k], mesh.indices[t + ((k + 1) % 3)]].sort((a, b) => a - b);
      edges.set(`${p}|${q}`, (edges.get(`${p}|${q}`) ?? 0) + 1);
    }
  assert.ok([...edges.values()].every(n => n % 2 === 0), 'closed');
  assert.equal(buildIntersectionMesh(lone, [0, 0, 0], 0.9, h, [0, 0, 6], 0.6), null);
});

test('molecules stay around the middle of the chamber', () => {
  const { model, sim } = chamber(['H2O', 'H2O'], { seed: 8, temperature: 100, at: [[-5, 0, 3], [-2.2, 0, 3]] });
  sim.advance(20000);
  let sum = 0;
  for (let k = 0; k < 100; k++) {
    sim.advance(200);
    sum += Math.hypot(...[0, 1, 2].map(i => (model.molecules[0].position[i] + model.molecules[1].position[i]) / 2));
  }
  assert.ok(sum / 100 < 1.5, `mean distance from the centre ${sum / 100}`);
});

test('every pair of species has finite energy and forces that match its gradient, ions included', () => {
  const ids = Object.keys(MOLECULES), h = 1e-5;
  for (const a of ids) for (const b of ids) {
    const { model, sim } = chamber([a, b], { at: [[-1.5, 0, 0], [1.4, 0, 0.5]] });
    const bodies = model.molecules;
    const { force } = sim.evaluate(bodies);
    for (let k = 0; k < 3; k++) {
      const at = d => { bodies[1].position[k] += d; const e = sim.evaluate(bodies).energy; bodies[1].position[k] -= d; return e; };
      near((at(-h) - at(h)) / (2 * h), force[1][k], 1e-2, `${a}–${b}`);
    }
  }
});

test('ions gather a realistic shell of water, O atoms inwards, and take part in no hydrogen bond', () => {
  for (const [id, least, most] of [['Na', 4.5, 6.6], ['Ca', 6.5, 8.6]]) {
    const { model, sim } = chamber([id, ...Array(14).fill('H2O')], { seed: 2, temperature: 300, at: [[0, 0, 0]] });
    const [ion, ...waters] = model.molecules;
    const hb = new HydrogenBonds();
    sim.advance(5000);
    let count = 0, length = 0;
    for (let k = 0; k < 50; k++) {
      sim.advance(100);
      hb.update(model.molecules, sim.time);
      const shell = ionShell(ion, model.molecules);
      count += shell.count / 50;
      length += shell.length / 50;
      assert.deepEqual(hb.countOf(ion.id), { donated: 0, accepted: 0 });
    }
    assert.ok(count > least && count < most, `${id}: ${count} molecules`);
    near(length, 2.42, 0.12, id);
    assert.ok(hb.bonds.length > 0, 'water molecules still bond to each other');
    for (const w of waters) {
      const [o, ...hs] = atomPositions(w).map(p => distance(p, ion.position));
      if (o < 2.8) assert.ok(hs.every(d => d > o), `${id}: O faces the ion`);
    }
  }
});

test('an ion alone moves at the right temperature and comes to rest at 0 K', () => {
  const { sim } = chamber(['Ca', 'Na'], { seed: 3, temperature: 300 });
  sim.advance(3000);
  let sum = 0;
  for (let k = 0; k < 2000; k++) { sim.advance(50); sum += sim.kineticTemperature(); }
  near(sum / 2000, 300, 40);
  const cold = chamber(['Na', 'H2O'], { seed: 3 });
  cold.sim.advance(60000);
  assert.ok(cold.sim.atRest());
});

test('every example fits into the chamber', () => {
  for (const p of hydrogenDemo.presets) {
    const { model } = chamber([]);
    for (const { species, position } of p.molecules) assert.ok(model.add(species, position ?? model.findFreeSpot()), p.id);
  }
});

test('only O atoms in the vicinity of an ion get an arrow towards it', () => {
  const { model } = chamber(['Ca', 'H2O', 'H2O', 'NH3'], { at: [[0, 0, 0], [2.8, 0, 0], [5.6, 0, 0], [-2.8, 0, 0]] });
  const [ion, near1] = model.molecules;
  const pairs = oxygensNearIons(model.molecules);
  assert.deepEqual(pairs.map(p => p.key), [`${near1.id}>${ion.id}`]);
  assert.deepEqual(pairs[0].from, atomPositions(near1)[0]);
  assert.deepEqual(pairs[0].to, ion.position);
  assert.ok(pairs[0].length < ION_VICINITY);
  model.remove(ion.id);
  assert.deepEqual(oxygensNearIons(model.molecules), []);
});
