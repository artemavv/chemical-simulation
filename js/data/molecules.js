/**
 * Rigid molecules of the hydrogen-bond demo: geometry and intermolecular interaction sites.
 *
 * Water is the published TIP5P model (Mahoney & Jorgensen 2000): positive charges on the H atoms,
 * negative charges where the two lone pairs are, and a Lennard-Jones sphere on O. Ammonia is built
 * the same way, with one lone pair; its charges were chosen here so that the pair energies come out
 * in the right order (tests/hydrogenBonds.test.js):
 * O–H···N ≥ O–H···O > N–H···O ≈ N–H···N.
 *
 * Body frame: origin = centre of mass, +z = from the heavy atom towards the H side (so lone pairs
 * point to −z). Its axes are the principal axes of inertia. Lengths Å, charges e, masses amu,
 * energies kJ/mol.
 */
import { getElement } from './elements.js';

const DEG = Math.PI / 180;

/**
 * @param heavy       element symbol of the central atom
 * @param bondLength  heavy–H distance
 * @param angle       H–heavy–H angle, degrees
 * @param hAzimuths   directions of the H atoms around z, degrees
 * @param lone        { distance, polar (from −z), azimuths } of the lone-pair charges
 * @param chargeH     charge of each H; the lone pairs share the opposite charge
 */
function molecule({ id, formula, name, heavy, bondLength, angle, hAzimuths, lone, chargeH, facts }) {
  const count = hAzimuths.length;
  // Polar angle β of the N–H / O–H bonds from z, from the H–X–H angle.
  const spread = (360 / count) * DEG;
  const sinB = Math.sin((angle * DEG) / 2) / Math.sin(spread / 2);
  const cosB = Math.sqrt(1 - sinB * sinB);
  const mX = getElement(heavy).mass, mH = getElement('H').mass;
  const mass = mX + count * mH;
  const shift = (count * mH * bondLength * cosB) / mass; // centre of mass, above the heavy atom
  const at = (radius, sin, cos, azimuth) => [
    radius * sin * Math.cos(azimuth * DEG), radius * sin * Math.sin(azimuth * DEG), radius * cos - shift];

  const atoms = [
    { symbol: heavy, position: [0, 0, -shift], mass: mX },
    ...hAzimuths.map(a => ({ symbol: 'H', position: at(bondLength, sinB, cosB, a), mass: mH })),
  ];
  const lonePairs = lone.azimuths.map(a => at(lone.distance, Math.sin(lone.polar * DEG), -Math.cos(lone.polar * DEG), a));
  const inertia = [0, 1, 2].map(k => atoms.reduce((sum, { position: p, mass: m }) => sum + m * (p[(k + 1) % 3] ** 2 + p[(k + 2) % 3] ** 2), 0));
  return Object.freeze({
    id, formula, name, heavy, bondLength, angle, atoms, lonePairs, inertia, mass, facts,
    /** Unit vectors from the heavy atom towards each lone pair. */
    lonePairDirections: lonePairs.map(p => { const d = [p[0], p[1], p[2] + shift]; const l = Math.hypot(...d); return d.map(v => v / l); }),
    /** Point charges: H atoms first (same order as atoms[1…]), then lone pairs. */
    charges: [
      ...atoms.slice(1).map(a => ({ q: chargeH, position: a.position })),
      ...lonePairs.map(position => ({ q: (-chargeH * count) / lonePairs.length, position })),
    ],
  });
}

export const MOLECULES = {
  H2O: molecule({
    id: 'H2O', formula: 'H₂O', name: 'Water', heavy: 'O', bondLength: 0.9572, angle: 104.52,
    hAzimuths: [0, 180], lone: { distance: 0.7, polar: 109.47 / 2, azimuths: [90, 270] }, chargeH: 0.241,
    facts: 'Two H atoms and two lone pairs: each molecule can take part in up to four hydrogen bonds, which lets water build a 3D network.',
  }),
  NH3: molecule({
    id: 'NH3', formula: 'NH₃', name: 'Ammonia', heavy: 'N', bondLength: 1.0124, angle: 106.67,
    hAzimuths: [90, 210, 330], lone: { distance: 0.5, polar: 0, azimuths: [0] }, chargeH: 0.19,
    facts: 'Three H atoms but only one lone pair: the lone pairs run out first. N is less electronegative than O, so N–H is a weaker donor than O–H.',
  }),
};

/** Lennard-Jones size (Å) and depth (kJ/mol) between heavy atoms. */
export const PAIR_LJ = {
  'O-O': { sigma: 3.12, epsilon: 0.6694 },
  'N-N': { sigma: 3.6, epsilon: 0.8 },
  'N-O': { sigma: 3.32, epsilon: 0.73 },
};

export function getMolecule(id) {
  const m = MOLECULES[id];
  if (!m) throw new Error(`Unknown molecule: ${id}`);
  return m;
}
