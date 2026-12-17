import { test } from 'node:test';
import assert from 'node:assert/strict';
import { analyze } from '../js/chem/bonding.js';
import { buildGeometry } from '../js/chem/geometry.js';
import { bondedOrbitals } from '../js/chem/bondedOrbitals.js';
import { LiveOrbitals } from '../js/chem/liveOrbitals.js';
import { mulberry32 } from '../js/chem/orbitals.js';
import { Simulation } from '../js/sim/simulation.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';
import { dot, sub, normalize, angleDeg } from '../js/chem/vec.js';

const close = (a, e, tol, msg = '') => assert.ok(Math.abs(a - e) <= tol, `${msg} expected ${e} ± ${tol}, got ${a}`);
function build(id, seed = 1) {
  const atoms = sigmaPiDemo.presets.find(p => p.id === id).atoms.map((a, i) => ({ id: i + 1, ...a }));
  const analysis = analyze(atoms), geo = buildGeometry(analysis, atoms);
  const orbitals = bondedOrbitals(analysis, geo, new Map(atoms.map(a => [a.id, a.symbol])));
  const sim = new Simulation(atoms.map(a => ({ ...a, position: geo.positions.get(a.id) })), analysis, [7, 5, 5], mulberry32(seed));
  return { atoms, analysis, geo, orbitals, sim, live: new LiveOrbitals(orbitals) };
}
const find = (orbitals, id, role) => orbitals.get(id).findIndex(o => o.role === role);

test('at the target geometry nothing changes', () => {
  for (const p of sigmaPiDemo.presets) {
    const { geo, orbitals, live } = build(p.id);
    live.update(geo.positions);
    for (const [id, list] of orbitals) list.forEach((o, k) => {
      const was = normalize(o.p);
      if (was) close(dot(live.direction(id, k), was), 1, 1e-6, `${p.id} atom ${id} ${o.role}${k}`);
    });
  }
});

test('while a molecule shakes, orbitals stay attached, orthogonal where they must be, and continuous', () => {
  for (const p of sigmaPiDemo.presets) {
    const { analysis, orbitals, sim, live } = build(p.id, 4);
    sim.temperature = 600;
    sim.tumble = true;
    let last = null;
    for (let t = 0; t < 400; t++) {
      sim.advance(1);
      const pos = sim.positions();
      live.update(pos);
      const now = new Map([...orbitals.keys()].map(id => [id, live.directions(id).slice()]));
      for (const [id, list] of orbitals) {
        const dirs = now.get(id);
        const axis = list.findIndex(o => o.role === 'sigma');
        list.forEach((o, k) => {
          if (!dirs[k]) return;
          close(Math.hypot(...dirs[k]), 1, 1e-6, p.id);
          if (o.role === 'sigma') close(dot(dirs[k], normalize(sub(pos.get(o.neighborId), pos.get(id)))), 1, 1e-9);
          if (o.kind === 'p' && o.role !== 'sigma' && o.role !== 'core' && dirs[axis] && analysis.atoms.get(id).neighbors.length === 1)
            close(dot(dirs[k], dirs[axis]), 0, 1e-6, `${p.id}: p ⟂ bond`);
          // Ammonia may turn inside out; everything else must not jump from one fs to the next.
          if (last && p.id !== 'nh3') assert.ok(dot(dirs[k], last.get(id)[k]) > 0.9, `${p.id} atom ${id} ${o.role} jumped at ${t} fs`);
        });
      }
      last = now;
    }
  }
});

test('twisting C=C turns its p orbitals apart by the twist angle', () => {
  const { orbitals, sim, live } = build('c2h4');
  const [g] = sim.twists;
  const [a, b] = [1, 2];
  for (let deg = 0; deg <= 180; deg += 10) {
    sim.setTwist(g, (deg * Math.PI) / 180);
    live.update(sim.positions());
    const axis = normalize(sub(sim.positions().get(b), sim.positions().get(a)));
    const overlap = live.piAlignment(a, find(orbitals, a, 'pi'), b, find(orbitals, b, 'pi'), axis);
    close(overlap, Math.abs(Math.cos((deg * Math.PI) / 180)), 1e-6, `${deg}°`);
  }
});

test('ammonia: the lone pair is opposite to the hydrogens, also after the pyramid inverts', () => {
  const { geo, orbitals, live } = build('nh3');
  const k = find(orbitals, 1, 'lone');
  const n = geo.positions.get(1);
  const lone = normalize(orbitals.get(1)[k].p);
  const mirrored = new Map([...geo.positions].map(([id, p]) => {
    const h = dot(sub(p, n), lone);
    return [id, p.map((v, i) => v - 2 * h * lone[i])];
  }));
  live.update(mirrored);
  close(dot(live.direction(1, k), lone), -1, 1e-6);
});

test('after a bond breaks, its orbital no longer follows the lost atom', () => {
  const { geo, orbitals, live } = build('ch4');
  const positions = new Map(geo.positions);
  const lost = 2;
  positions.set(lost, [0, 4, 3]);
  live.update(positions, (a, b) => a === lost || b === lost);
  const k = orbitals.get(1).findIndex(o => o.neighborId === lost);
  const others = orbitals.get(1).map((o, i) => i).filter(i => orbitals.get(1)[i].role === 'sigma' && i !== k);
  for (const i of others) close(angleDeg(live.direction(1, k), live.direction(1, i)), 109.47, 0.1);
});
