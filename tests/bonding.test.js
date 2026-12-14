import { test } from 'node:test';
import assert from 'node:assert/strict';
import { analyze, hillFormula, describeFormula } from '../js/chem/bonding.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';

/** Builds atoms with ids from [symbol, x, z] (y = 0) or [symbol, x, y, z]. */
const mk = list => list.map(([symbol, ...c], i) => ({ id: i + 1, symbol, position: c.length === 2 ? [c[0], 0, c[1]] : c }));
const fromPreset = id => sigmaPiDemo.presets.find(p => p.id === id).atoms.map((a, i) => ({ id: i + 1, ...a }));

/** Compact bond description like ['C=C', 'C-H', ...] sorted. */
function bondList(result, atoms) {
  const sym = new Map(atoms.map(a => [a.id, a.symbol]));
  return result.bonds.map(b => [sym.get(b.a), sym.get(b.b)].sort().join(['', '-', '=', '≡'][b.order])).sort();
}

const EXPECTED = {
  h2:   { formula: 'H₂', bonds: ['H-H'], sigma: 1, pi: 0, hyb: { H: 's' } },
  hcl:  { formula: 'HCl', bonds: ['Cl-H'], sigma: 1, pi: 0, hyb: { H: 's', Cl: 'p' } },
  f2:   { formula: 'F₂', bonds: ['F-F'], sigma: 1, pi: 0, hyb: { F: 'p' } },
  cl2:  { formula: 'Cl₂', bonds: ['Cl-Cl'], sigma: 1, pi: 0, hyb: { Cl: 'p' } },
  o2:   { formula: 'O₂', bonds: ['O=O'], sigma: 1, pi: 1, hyb: { O: 'p' } },
  n2:   { formula: 'N₂', bonds: ['N≡N'], sigma: 1, pi: 2, hyb: { N: 'p' } },
  h2o:  { formula: 'H₂O', bonds: ['H-O', 'H-O'], sigma: 2, pi: 0, hyb: { O: 'sp3', H: 's' } },
  nh3:  { formula: 'NH₃', bonds: ['H-N', 'H-N', 'H-N'], sigma: 3, pi: 0, hyb: { N: 'sp3' } },
  ch4:  { formula: 'CH₄', bonds: Array(4).fill('C-H'), sigma: 4, pi: 0, hyb: { C: 'sp3' } },
  c2h6: { formula: 'C₂H₆', bonds: ['C-C', ...Array(6).fill('C-H')].sort(), sigma: 7, pi: 0, hyb: { C: 'sp3' } },
  c2h4: { formula: 'C₂H₄', bonds: ['C=C', ...Array(4).fill('C-H')].sort(), sigma: 5, pi: 1, hyb: { C: 'sp2' } },
  c2h2: { formula: 'C₂H₂', bonds: ['C≡C', 'C-H', 'C-H'].sort(), sigma: 3, pi: 2, hyb: { C: 'sp' } },
  co2:  { formula: 'CO₂', bonds: ['C=O', 'C=O'], sigma: 2, pi: 2, hyb: { C: 'sp', O: 'p' } },
  hcn:  { formula: 'HCN', bonds: ['C≡N', 'C-H'].sort(), sigma: 2, pi: 2, hyb: { C: 'sp', N: 'p' } },
  ch2o: { formula: 'CH₂O', bonds: ['C=O', 'C-H', 'C-H'].sort(), sigma: 3, pi: 1, hyb: { C: 'sp2', O: 'p' } },
};

for (const [id, exp] of Object.entries(EXPECTED)) {
  test(`preset ${id}: ${exp.bonds.join(' ')}`, () => {
    const atoms = fromPreset(id);
    const r = analyze(atoms);
    assert.equal(r.issues.length, 0, JSON.stringify(r.issues));
    assert.equal(r.molecules.length, 1);
    assert.equal(r.molecules[0].formula, exp.formula);
    assert.deepEqual(bondList(r, atoms), exp.bonds);
    assert.equal(r.sigma, exp.sigma);
    assert.equal(r.pi, exp.pi);
    for (const a of atoms) if (exp.hyb[a.symbol]) assert.equal(r.atoms.get(a.id).hybridization, exp.hyb[a.symbol], a.symbol);
  });
}

test('every preset is covered by the expectations above', () => {
  assert.deepEqual(sigmaPiDemo.presets.map(p => p.id).sort(), Object.keys(EXPECTED).sort());
});

test('lone pairs follow the octet rule', () => {
  const atoms = fromPreset('h2o');
  const r = analyze(atoms);
  const O = r.atoms.get(atoms.find(a => a.symbol === 'O').id);
  assert.equal(O.lonePairs, 2);
  assert.equal(O.stericNumber, 4);
  const n2 = analyze(fromPreset('n2'));
  assert.equal(n2.atoms.get(1).lonePairs, 1);
  const hcl = analyze(fromPreset('hcl'));
  assert.equal(hcl.atoms.get(2).lonePairs, 3);
});

test('helium forms no bonds and is explained', () => {
  const r = analyze(mk([['He', 0, 0], ['H', 1, 0]]));
  assert.equal(r.bonds.length, 0);
  assert.ok(r.issues.some(i => i.code === 'noble-gas' && i.atomIds[0] === 1));
  assert.ok(r.issues.some(i => i.code === 'no-free-valence' || i.code === 'too-far'));
  assert.equal(r.ok, false);
});

test('atoms beyond the cutoff do not bond', () => {
  const r = analyze(mk([['H', -3, 0], ['H', 3, 0]]));
  assert.equal(r.bonds.length, 0);
  assert.equal(r.issues.filter(i => i.code === 'too-far').length, 2);
});

test('odd hydrogen is left over as a radical', () => {
  const r = analyze(mk([['H', 0, 0], ['H', 1, 0], ['H', 0.5, 1.5]]));
  assert.equal(r.bonds.length, 1);
  assert.equal(r.molecules.filter(m => !m.isolated).length, 1);
  assert.ok(r.issues.some(i => i.code === 'no-free-valence'));
});

test('H placed next to N in HCN still bonds to carbon (local search)', () => {
  const atoms = mk([['C', -1, 0], ['N', 1, 0], ['H', 2.2, 0.8]]);
  const r = analyze(atoms);
  assert.deepEqual(bondList(r, atoms), ['C-H', 'C≡N']);
  assert.equal(r.issues.length, 0);
});

test('extra hydrogens form H₂ next to a saturated molecule', () => {
  const atoms = mk([['C', 0, 0], ['H', 1.5, 0], ['H', -1.5, 0], ['H', 0, 1.5], ['H', 0, -1.5], ['H', 2.5, 1], ['H', 3.2, 1.6]]);
  const r = analyze(atoms);
  assert.deepEqual(r.molecules.map(m => m.formula).sort(), ['CH₄', 'H₂']);
  assert.equal(r.issues.length, 0);
});

test('placement decides between ambiguous structures: two waters vs H₂O₂ + H₂', () => {
  // Two O atoms 3 Å apart (within cutoff), each with two nearby H: two water molecules.
  const atoms = mk([['O', -1.5, 0], ['H', -2.4, 1], ['H', -2.4, -1], ['O', 1.5, 0], ['H', 2.4, 1], ['H', 2.4, -1]]);
  const r = analyze(atoms);
  assert.deepEqual(r.molecules.map(m => m.formula), ['H₂O', 'H₂O']);
});

test('ethylene vs two CH2 radicals: the C=C bond is kept', () => {
  const r = analyze(fromPreset('c2h4'));
  assert.equal(r.molecules.length, 1);
});

test('unsaturated carbon is reported as a radical', () => {
  const r = analyze(mk([['C', 0, 0], ['H', 1.5, 0], ['H', -1.5, 0], ['H', 0, 1.5]]));
  assert.ok(r.issues.some(i => i.code === 'unpaired' && i.atomIds[0] === 1));
  assert.equal(r.atoms.get(1).unpaired, 1);
});

test('separate groups become separate molecules', () => {
  const atoms = mk([['N', -5, 0], ['N', -4, 0], ['O', 4, 0], ['O', 5, 0]]);
  const r = analyze(atoms);
  assert.deepEqual(r.molecules.map(m => m.formula), ['N₂', 'O₂']);
  assert.deepEqual(bondList(r, atoms), ['N≡N', 'O=O']);
});

test('bond data is attached', () => {
  const r = analyze(fromPreset('n2'));
  assert.equal(r.bonds[0].length, 1.10);
  assert.equal(r.bonds[0].energy, 945);
});

test('Hill formulas and names', () => {
  assert.equal(hillFormula(['H', 'Cl']), 'ClH');
  assert.equal(hillFormula(['O', 'C', 'O']), 'CO2');
  assert.equal(hillFormula(['H', 'N', 'H', 'H']), 'H3N');
  assert.deepEqual(describeFormula(['H', 'N', 'H', 'H']), { formula: 'NH₃', name: 'ammonia', hill: 'H3N' });
  assert.equal(describeFormula(['C', 'C', 'C', 'C', 'H']).name, null);
});
