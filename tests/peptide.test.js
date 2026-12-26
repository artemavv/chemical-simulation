import test from 'node:test';
import assert from 'node:assert/strict';
import { buildPeptide, alignAlongX, helixAxis, backboneHydrogenBonds, dihedral, placeAtom, BACKBONE, ALPHA_HELIX } from '../js/chem/peptide.js';
import { alphaHelixStructure as alphaHelixDemo } from '../js/demos/proteins.js';
import { angleDeg, distance, sub } from '../js/chem/vec.js';

const near = (a, b, tolerance, message) => assert.ok(Math.abs(a - b) <= tolerance, `${message ?? ''} ${a} ≉ ${b} ± ${tolerance}`);
const atomOf = (s, residue, name) => s.atoms.find(a => a.residue === residue && a.name === name).position;

test('placeAtom reproduces bond length, angle and dihedral', () => {
  const a = [1, 1, 0], b = [0, 0, 0], c = [1.5, 0, 0];
  for (const torsion of [-170, -60, 0, 45, 180]) {
    const d = placeAtom(a, b, c, 1.3, 115, torsion);
    near(distance(c, d), 1.3, 1e-9);
    near(angleDeg(sub(b, c), sub(d, c)), 115, 1e-9);
    const t = dihedral(a, b, c, d);
    near(Math.abs(t - torsion) % 360 === 0 ? 0 : Math.min(Math.abs(t - torsion), 360 - Math.abs(t - torsion)), 0, 1e-9, `torsion ${torsion}`);
  }
});

test('peptide: atom count, bond lengths and backbone dihedrals', () => {
  const n = 6;
  const s = buildPeptide(n);
  // per residue N CA C O CB, H on all but the first, 3 H on the N-terminus, OXT at the C-terminus
  assert.equal(s.atoms.length, 5 * n + (n - 1) + 3 + 1);
  assert.equal(s.bonds.length, s.atoms.length - 1, 'a chain is a tree');
  const expected = { 'N-CA': BACKBONE.NCA, 'CA-C': BACKBONE.CAC, 'C-O': BACKBONE.CO, 'C-N': BACKBONE.CN, 'N-H': BACKBONE.NH, 'CA-CB': BACKBONE.CACB };
  for (const [i, j] of s.bonds) {
    const key = `${s.atoms[i].name}-${s.atoms[j].name}`.replace(/H\d/, 'H').replace('OXT', 'O');
    near(distance(s.atoms[i].position, s.atoms[j].position), expected[key], 1e-9, key);
  }
  for (let r = 2; r < n; r++) {
    near(dihedral(atomOf(s, r - 1, 'C'), atomOf(s, r, 'N'), atomOf(s, r, 'CA'), atomOf(s, r, 'C')), ALPHA_HELIX.phi, 1e-6, 'φ');
    near(dihedral(atomOf(s, r, 'N'), atomOf(s, r, 'CA'), atomOf(s, r, 'C'), atomOf(s, r + 1, 'N')), ALPHA_HELIX.psi, 1e-6, 'ψ');
    near(Math.abs(dihedral(atomOf(s, r, 'CA'), atomOf(s, r, 'C'), atomOf(s, r + 1, 'N'), atomOf(s, r + 1, 'CA'))), 180, 1e-6, 'ω');
    // planar trans peptide: amide H points away from the carbonyl O
    near(Math.abs(dihedral(atomOf(s, r - 1, 'O'), atomOf(s, r - 1, 'C'), atomOf(s, r, 'N'), atomOf(s, r, 'H'))), 180, 1e-6, 'O=C–N–H');
  }
});

test('Cβ sits on the L side: improper dihedral N–C–Cα–Cβ ≈ +122°', () => {
  const s = buildPeptide(4);
  for (let r = 1; r <= 4; r++) near(dihedral(atomOf(s, r, 'N'), atomOf(s, r, 'C'), atomOf(s, r, 'CA'), atomOf(s, r, 'CB')), 122, 4);
});

test('α-helix: 3.6 residues per turn, 1.5 Å rise, right-handed, Cα radius 2.3 Å', () => {
  const s = buildPeptide(10);
  const axis = helixAxis(s.atoms.filter(a => a.name === 'CA').map(a => a.position));
  near(axis.perTurn, 3.6, 0.05);
  near(axis.rise, 1.53, 0.05);
  near(axis.radius, 2.3, 0.05);
  // right-handed: Cα atoms turn counter-clockwise looking down the axis towards the N-terminus
  const aligned = alignAlongX(s);
  const ca = aligned.atoms.filter(a => a.name === 'CA').map(a => a.position);
  const turn = Math.atan2(ca[1][2], ca[1][1]) - Math.atan2(ca[0][2], ca[0][1]);
  assert.ok(Math.sin(turn) > 0, 'right-handed');
});

test('alignAlongX: axis along x through the origin, chain centred', () => {
  const s = alignAlongX(buildPeptide(11));
  const axis = helixAxis(s.atoms.filter(a => a.name === 'CA').map(a => a.position));
  near(axis.direction[0], 1, 1e-9);
  near(Math.hypot(axis.point[1], axis.point[2]), 0, 1e-9);
  const xs = s.atoms.map(a => a.position[0]);
  near(Math.min(...xs) + Math.max(...xs), 0, 1e-9);
});

test('hydrogen bonds: every C=O of residue i to the N–H of residue i + 4, nothing else', () => {
  for (const n of [5, 8, 11, 14]) {
    const s = buildPeptide(n);
    const bonds = backboneHydrogenBonds(s);
    assert.deepEqual(bonds.map(b => [b.acceptorResidue, b.donorResidue]), Array.from({ length: n - 4 }, (_, k) => [k + 1, k + 5]));
    for (const b of bonds) {
      near(b.length, 2.1, 0.15, 'H···O');
      near(distance(s.atoms[b.donor].position, s.atoms[b.acceptor].position), 3.0, 0.15, 'N···O');
      assert.ok(b.angle > 150, `N–H···O angle ${b.angle}`);
      assert.equal(s.atoms[b.carbon].name, 'C');
    }
  }
});

test('extended chain (β-strand dihedrals) has no internal hydrogen bonds', () => {
  assert.equal(backboneHydrogenBonds(buildPeptide(10, { phi: -120, psi: 130 })).length, 0);
});

test('the demo helix fits inside its chamber', () => {
  const s = alignAlongX(buildPeptide(alphaHelixDemo.residues));
  for (const { position } of s.atoms)
    position.forEach((v, k) => assert.ok(Math.abs(v) < alphaHelixDemo.halfExtents[k] - 0.8, `atom at ${position} too close to the wall`));
});
