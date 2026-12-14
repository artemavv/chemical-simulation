import { test } from 'node:test';
import assert from 'node:assert/strict';
import { ChamberModel } from '../js/core/model.js';

const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);

test('adds atoms and emits events', () => {
  const m = new ChamberModel();
  const events = [];
  m.on('atom-added', a => events.push(['added', a.symbol]));
  m.on('changed', () => events.push(['changed']));
  const a = m.addAtom('C', [0, 0, 0]);
  assert.equal(a.symbol, 'C');
  assert.equal(m.count, 1);
  assert.deepEqual(events, [['added', 'C'], ['changed']]);
});

test('clamps positions inside the chamber, keeping the sphere inside', () => {
  const m = new ChamberModel({ halfExtents: [7, 5, 5] });
  const a = m.addAtom('Cl', [100, -100, 3]);
  assert.deepEqual(a.position, [7 - 1.02, -5 + 1.02, 3]);
});

test('pushes overlapping atoms apart to at least the sum of covalent radii', () => {
  const m = new ChamberModel();
  const c = m.addAtom('C', [0, 0, 0]);
  const h = m.addAtom('H', [0.1, 0, 0]);
  assert.ok(dist(c.position, h.position) >= ChamberModel.minDistance('C', 'H') - 1e-9);
  // Exactly coincident atoms must still be separated.
  const o = m.addAtom('O', [0, 0, 0]);
  for (const other of [c, h]) {
    assert.ok(dist(o.position, other.position) >= ChamberModel.minDistance('O', other.symbol) - 1e-6);
  }
});

test('moveAtom resolves overlaps and keeps atom in bounds', () => {
  const m = new ChamberModel();
  const a = m.addAtom('N', [-3, 0, 0]);
  const b = m.addAtom('N', [3, 0, 0]);
  m.moveAtom(b.id, [-3, 0, 0]);
  assert.ok(dist(a.position, b.position) >= ChamberModel.minDistance('N', 'N') - 1e-9);
  m.moveAtom(b.id, [0, 50, 0]);
  assert.equal(b.position[1], 5 - 0.71);
});

test('respects maxAtoms', () => {
  const m = new ChamberModel({ maxAtoms: 2 });
  assert.ok(m.addAtom('H', [0, 0, 0]));
  assert.ok(m.addAtom('H', [2, 0, 0]));
  assert.equal(m.addAtom('H', [4, 0, 0]), null);
  assert.ok(m.isFull());
});

test('selection follows removal and clear', () => {
  const m = new ChamberModel();
  const a = m.addAtom('O', [0, 0, 0]);
  const sel = [];
  m.on('selection-changed', id => sel.push(id));
  m.select(a.id);
  assert.equal(m.selected, a);
  m.removeAtom(a.id);
  assert.equal(m.selectedId, null);
  assert.deepEqual(sel, [a.id, null]);
  m.select(999); // unknown id → no selection
  assert.equal(m.selectedId, null);
});

test('lockY resolves overlaps horizontally and never changes y', () => {
  const m = new ChamberModel();
  const below = m.addAtom('C', [0, -0.5, 0]);
  const a = m.addAtom('O', [0.2, 0, 0.1], { lockY: true });
  assert.equal(a.position[1], 0);
  assert.ok(dist(a.position, below.position) >= ChamberModel.minDistance('O', 'C') - 1e-6);
  const b = m.addAtom('N', [0, 0, 0], { lockY: true });
  m.moveAtom(b.id, [0.2, 0, 0.1], { lockY: true }); // straight onto atom a
  assert.equal(b.position[1], 0);
  for (const other of [below, a])
    assert.ok(dist(b.position, other.position) >= ChamberModel.minDistance('N', other.symbol) - 1e-6);
});

test('findFreeSpot stays in the horizontal plane', () => {
  const m = new ChamberModel();
  for (let i = 0; i < 6; i++) assert.equal(m.addAtom('C', m.findFreeSpot('C')).position[1], 0);
  assert.equal(m.findFreeSpot('H', 1.5)[1], 1.5);
});

test('findFreeSpot returns non-overlapping positions for many atoms', () => {
  const m = new ChamberModel({ maxAtoms: 12 });
  for (let i = 0; i < 12; i++) m.addAtom(i % 2 ? 'H' : 'C', m.findFreeSpot(i % 2 ? 'H' : 'C'));
  const atoms = m.atoms;
  for (let i = 0; i < atoms.length; i++)
    for (let j = i + 1; j < atoms.length; j++)
      assert.ok(dist(atoms[i].position, atoms[j].position) >= ChamberModel.minDistance(atoms[i].symbol, atoms[j].symbol) - 1e-9);
});
