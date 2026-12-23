/**
 * Geometry of a polypeptide chain in an α-helix, built from internal coordinates (bond lengths,
 * bond angles, dihedrals φ / ψ / ω), and the backbone hydrogen bonds found from the positions.
 * DOM-free.
 *
 * The chain is poly-alanine: backbone N, Cα, C, O, the amide H on N and the side chain Cβ.
 * H atoms on carbon are left out (they take no part in hydrogen bonds). The N-terminus is NH₃⁺,
 * the C-terminus COO⁻.
 */
import { add, sub, scale, dot, cross, length, normalize, distance, angleDeg } from './vec.js';

/** Bond lengths (Å) and angles (°) of the peptide backbone (Engh & Huber 1991). */
export const BACKBONE = {
  NCA: 1.458, CAC: 1.525, CN: 1.329, CO: 1.231, NH: 1.01, CACB: 1.53,
  N_CA_C: 111.2, CA_C_N: 116.2, C_N_CA: 121.7, CA_C_O: 120.5, CA_N_H: 109.5, CA_C_OXT: 117,
};

/** Backbone dihedrals of the right-handed α-helix, degrees. */
export const ALPHA_HELIX = { phi: -57, psi: -47, omega: 180 };

/** Hydrogen bond N–H···O: H···O at most this far (Å), N–H···O angle at least this (°). */
export const HBOND_MAX_DISTANCE = 2.5;
export const HBOND_MIN_ANGLE = 120;

const rad = deg => (deg * Math.PI) / 180;

/**
 * Position of atom D from A, B, C: |CD| = bond, angle B–C–D = angle, dihedral A–B–C–D = torsion
 * (natural extension reference frame).
 */
export function placeAtom(a, b, c, bond, angle, torsion) {
  const bc = normalize(sub(c, b));
  const n = normalize(cross(sub(b, a), bc));
  const m = cross(n, bc);
  const t = rad(angle), p = rad(torsion);
  const d = [-bond * Math.cos(t), bond * Math.sin(t) * Math.cos(p), bond * Math.sin(t) * Math.sin(p)];
  return add(c, add(scale(bc, d[0]), add(scale(m, d[1]), scale(n, d[2]))));
}

/** Dihedral angle A–B–C–D, degrees in (−180, 180]. */
export function dihedral(a, b, c, d) {
  const b0 = sub(a, b), b1 = normalize(sub(c, b)), b2 = sub(d, c);
  const v = sub(b0, scale(b1, dot(b0, b1)));
  const w = sub(b2, scale(b1, dot(b2, b1)));
  return (Math.atan2(dot(cross(b1, v), w), dot(v, w)) * 180) / Math.PI;
}

/**
 * Builds the chain. phi / psi are one angle for all residues or an array with one per residue
 * (index 0 = residue 1; φ of residue 1 and ψ of the last residue have no effect).
 * @returns {{ atoms: {symbol, name, residue, position}[], bonds: [number, number][], residues: number }}
 *   residue numbers start at 1; atom names follow PDB usage (N, CA, C, O, H, CB, OXT, H1–H3).
 */
export function buildPeptide(residues, { phi = ALPHA_HELIX.phi, psi = ALPHA_HELIX.psi, omega = ALPHA_HELIX.omega } = {}) {
  const B = BACKBONE;
  const atoms = [], bonds = [];
  const phiOf = i => (Array.isArray(phi) ? phi[i] : phi), psiOf = i => (Array.isArray(psi) ? psi[i] : psi);
  const addAtom = (symbol, name, residue, position) => atoms.push({ symbol, name, residue, position }) - 1;

  // Backbone N, Cα, C of every residue.
  const N = [], CA = [], C = [];
  N[0] = [0, 0, 0];
  CA[0] = [B.NCA, 0, 0];
  C[0] = add(CA[0], [-B.CAC * Math.cos(rad(B.N_CA_C)), B.CAC * Math.sin(rad(B.N_CA_C)), 0]);
  for (let i = 1; i < residues; i++) {
    N[i] = placeAtom(N[i - 1], CA[i - 1], C[i - 1], B.CN, B.CA_C_N, psiOf(i - 1));
    CA[i] = placeAtom(CA[i - 1], C[i - 1], N[i], B.NCA, B.C_N_CA, omega);
    C[i] = placeAtom(C[i - 1], N[i], CA[i], B.CAC, B.N_CA_C, phiOf(i));
  }

  const index = [];
  for (let i = 0; i < residues; i++) {
    const r = i + 1;
    const at = {
      N: addAtom('N', 'N', r, N[i]),
      CA: addAtom('C', 'CA', r, CA[i]),
      C: addAtom('C', 'C', r, C[i]),
      // O lies in the peptide plane, opposite to the next N.
      O: addAtom('O', 'O', r, placeAtom(N[i], CA[i], C[i], B.CO, B.CA_C_O, psiOf(i) + 180)),
    };
    bonds.push([at.N, at.CA], [at.CA, at.C], [at.C, at.O]);
    // Amide H: in the peptide plane, on the bisector opposite to the previous C and to Cα.
    if (i > 0) {
      const dir = normalize(add(normalize(sub(N[i], C[i - 1])), normalize(sub(N[i], CA[i]))));
      at.H = addAtom('H', 'H', r, add(N[i], scale(dir, B.NH)));
      bonds.push([at.N, at.H], [index[i - 1].C, at.N]);
    } else {
      // N-terminus NH₃⁺: three H atoms staggered about the N–Cα bond.
      for (const [k, t] of [60, 180, -60].entries()) {
        const h = addAtom('H', `H${k + 1}`, r, placeAtom(C[i], CA[i], N[i], B.NH, B.CA_N_H, t));
        bonds.push([at.N, h]);
      }
    }
    // Side chain Cβ of an L-amino acid (ideal tetrahedral position from N, Cα, C).
    const b = sub(CA[i], N[i]), c = sub(C[i], CA[i]), a = cross(b, c);
    const cb = add(CA[i], add(scale(a, -0.58273431), add(scale(b, 0.56802827), scale(c, -0.54067466))));
    at.CB = addAtom('C', 'CB', r, add(CA[i], scale(normalize(sub(cb, CA[i])), B.CACB)));
    bonds.push([at.CA, at.CB]);
    // C-terminus COO⁻: the second O takes the place of the next residue's N.
    if (i === residues - 1) {
      const oxt = addAtom('O', 'OXT', r, placeAtom(N[i], CA[i], C[i], B.CO, B.CA_C_OXT, psiOf(i)));
      bonds.push([at.C, oxt]);
    }
    index.push(at);
  }
  return { atoms, bonds, residues };
}

/**
 * Axis of an ideal helix from its Cα atoms (the first four are used): unit direction (N- to
 * C-terminus), a point on it, radius of the Cα spiral, rise per residue (Å) and residues per turn.
 * direction is null when the points lie on a straight line.
 */
export function helixAxis(caPositions) {
  const [p0, p1, p2, p3] = caPositions;
  const b1 = add(sub(p0, p1), sub(p2, p1)); // bisectors point at the axis
  const b2 = add(sub(p1, p2), sub(p3, p2));
  let direction = normalize(cross(b1, b2));
  if (!direction || !normalize(b1)) return { direction: null, point: null, radius: Infinity, rise: 0, perTurn: Infinity }; // straight: no helix
  if (dot(direction, sub(p2, p1)) < 0) direction = scale(direction, -1);
  const step = sub(p2, p1);
  const rise = dot(step, direction);
  const chord = length(sub(step, scale(direction, rise)));
  const turn = rad(angleDeg(b1, b2));
  const radius = chord / (2 * Math.sin(turn / 2));
  return { direction, point: add(p1, scale(normalize(b1), radius)), radius, rise, perTurn: (2 * Math.PI) / turn };
}

/**
 * Moves the chain so the helix axis runs along +x through the origin, centred on the chain.
 * Returns a new structure; the input is left unchanged.
 */
export function alignAlongX(structure) {
  const ca = structure.atoms.filter(a => a.name === 'CA').map(a => a.position);
  const { direction, point } = helixAxis(ca);
  // Rotation taking `direction` to +x (Rodrigues), then centre the atoms' extent along the axis.
  const x = [1, 0, 0];
  const axis = cross(direction, x), s = length(axis), c = dot(direction, x);
  const rotate = v => {
    if (s < 1e-9) return c > 0 ? v : [-v[0], -v[1], v[2]];
    const k = scale(axis, 1 / s);
    return add(add(scale(v, c), scale(cross(k, v), s)), scale(k, dot(k, v) * (1 - c)));
  };
  const moved = structure.atoms.map(a => rotate(sub(a.position, point)));
  const xs = moved.map(p => p[0]);
  const shift = (Math.min(...xs) + Math.max(...xs)) / 2;
  return {
    ...structure,
    atoms: structure.atoms.map((a, k) => ({ ...a, position: [moved[k][0] - shift, moved[k][1], moved[k][2]] })),
  };
}

/**
 * Backbone hydrogen bonds N–H···O=C, found from the positions.
 * @returns {{ donor, hydrogen, acceptor, carbon, donorResidue, acceptorResidue, length, angle }[]}
 *   atom indices; length = H···O (Å); angle = N–H···O (°); sorted by acceptor residue.
 */
export function backboneHydrogenBonds({ atoms, bonds }) {
  const partner = new Map(); // atom index → first bonded atom
  for (const [a, b] of bonds) {
    if (!partner.has(a)) partner.set(a, b);
    if (!partner.has(b)) partner.set(b, a);
  }
  const found = [];
  atoms.forEach((h, hi) => {
    if (h.name !== 'H') return; // amide H only
    const ni = partner.get(hi);
    atoms.forEach((o, oi) => {
      if (o.name !== 'O' || o.residue === h.residue) return;
      const d = distance(h.position, o.position);
      if (d > HBOND_MAX_DISTANCE) return;
      const angle = angleDeg(sub(atoms[ni].position, h.position), sub(o.position, h.position));
      if (angle < HBOND_MIN_ANGLE) return;
      found.push({ donor: ni, hydrogen: hi, acceptor: oi, carbon: partner.get(oi), donorResidue: h.residue,
        acceptorResidue: o.residue, length: d, angle });
    });
  });
  return found.sort((a, b) => a.acceptorResidue - b.acceptorResidue);
}
