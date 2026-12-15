import { test } from 'node:test';
import assert from 'node:assert/strict';
import { analyze } from '../js/chem/bonding.js';
import { buildGeometry, fitInside } from '../js/chem/geometry.js';
import { bondedOrbitals, partnerOrbital, HYBRID_COEFFICIENTS } from '../js/chem/bondedOrbitals.js';
import { psi } from '../js/chem/orbitals.js';
import { getElement } from '../js/data/elements.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';
import { sub, add, scale, dot, length } from '../js/chem/vec.js';

const close = (a, e, tol, msg = '') => assert.ok(Math.abs(a - e) <= tol, `${msg} expected ${e} ± ${tol}, got ${a}`);

function build(id) {
  const atoms = sigmaPiDemo.presets.find(p => p.id === id).atoms.map((a, i) => ({ id: i + 1, ...a }));
  const analysis = analyze(atoms);
  const geometry = buildGeometry(analysis, atoms);
  const symbols = new Map(atoms.map(a => [a.id, a.symbol]));
  return { atoms, analysis, geometry, orbitals: bondedOrbitals(analysis, geometry, symbols) };
}

test('hybrid coefficients are normalized and give orthogonal hybrids', () => {
  const cosines = { sp: -1, sp2: -0.5, sp3: -1 / 3 };
  for (const [h, [a, b]] of Object.entries(HYBRID_COEFFICIENTS)) {
    close(a * a + b * b, 1, 1e-12, h);
    close(a * a + b * b * cosines[h], 0, 1e-12, `${h} orthogonality`);
  }
});

for (const preset of sigmaPiDemo.presets) {
  test(`${preset.id}: valence electrons, σ/π partners and directions`, () => {
    const { atoms, analysis, geometry, orbitals } = build(preset.id);
    const pos = id => geometry.positions.get(id);
    for (const a of atoms) {
      const list = orbitals.get(a.id);
      const valence = list.filter(o => o.shell === 'valence');
      assert.equal(valence.reduce((s, o) => s + o.electrons, 0), getElement(a.symbol).valenceElectrons, `${a.symbol} electrons`);
      // Valence orbital count: 1 for H, 4 (s + 3p) otherwise.
      assert.equal(valence.length, a.symbol === 'H' ? 1 : 4, `${a.symbol} orbital count`);
      for (const o of valence) close(o.s * o.s + dot(o.p, o.p), 1, 1e-9, 'normalized');

      for (const o of valence.filter(v => v.role === 'sigma' || v.role === 'pi')) {
        const partner = partnerOrbital(orbitals, a.id, o);
        assert.ok(partner, `${preset.id}: ${a.symbol} ${o.role} has a partner`);
        const toPartner = sub(pos(o.neighborId), pos(a.id));
        if (o.role === 'sigma') {
          // The big lobe points at the partner: ψ is larger halfway to it than on the far side.
          const mid = scale(toPartner, 0.5);
          assert.ok(psi(o, ...mid) > Math.abs(psi(o, ...scale(mid, -1))) - 1e-12, `${preset.id}: σ lobe toward partner`);
          assert.ok(psi(o, ...mid) > 0);
        } else {
          close(dot(o.p, toPartner) / length(toPartner), 0, 1e-9, 'π ⟂ bond');
          assert.ok(dot(o.p, partner.p) > 0.999, 'π partners parallel with equal sign');
        }
      }
    }
    assert.equal(
      [...orbitals.values()].flat().filter(o => o.role === 'pi').length / 2, analysis.pi, 'π orbital pairs = π bonds');
  });
}

test('water: two σ hybrids and two lone-pair hybrids, all sp³', () => {
  const { orbitals, atoms } = build('h2o');
  const o = atoms.find(a => a.symbol === 'O').id;
  const val = orbitals.get(o).filter(x => x.shell === 'valence');
  assert.deepEqual(val.map(x => `${x.kind}:${x.role}`).sort(), ['hybrid:lone', 'hybrid:lone', 'hybrid:sigma', 'hybrid:sigma']);
  assert.ok(val.every(x => x.label === 'sp³'));
});

test('N₂: σ from p, two π, lone pair in s', () => {
  const { orbitals } = build('n2');
  const roles = orbitals.get(1).filter(x => x.shell === 'valence').map(x => `${x.kind}:${x.role}`).sort();
  assert.deepEqual(roles, ['p:pi', 'p:pi', 'p:sigma', 's:lone']);
});

test('fitInside shifts a molecule back into the chamber, keeping its shape', () => {
  const positions = new Map([[1, [6.5, 0, 0]], [2, [8, 0, 0]], [3, [0, 0, 0]]]);
  const molecules = [{ atomIds: [1, 2], isolated: false }, { atomIds: [3], isolated: true }];
  fitInside(positions, molecules, [7, 5, 5], () => 0.5);
  close(positions.get(2)[0], 6.5, 1e-12);
  close(positions.get(2)[0] - positions.get(1)[0], 1.5, 1e-12);
  assert.deepEqual(positions.get(3), [0, 0, 0]);
});
