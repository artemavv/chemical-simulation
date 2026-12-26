/**
 * Thermal motion of a peptide chain: Metropolis Monte Carlo over the backbone dihedrals φ / ψ
 * (bond lengths and angles stay fixed), sampled at a chosen temperature. DOM-free.
 *
 * Energy (kJ/mol):
 *  - Ramachandran term per residue: wells for the α-helix, β-strand and polyproline-II regions.
 *    The coil wells are wider than the helix well, so an unfolded chain has more ways to be
 *    arranged (entropy): this is what wins at high temperature.
 *  - Hydrogen bonds N–H···O=C between residues ≥ 3 apart, from the positions (distance and angle).
 *    In a helix every bond needs three helical residues in a row, so bonds help each other.
 *  - Steric repulsion between atoms of residues ≥ 2 apart, and soft walls of the chamber.
 *
 * The parameters are chosen so the helix mostly holds at room temperature (about 5 of 7 bonds at
 * 300 K), unwinds around 330–350 K and is a random coil from 400 K, roughly as short helical peptides do.
 * The model has no water, so it is qualitative; a chain that has unfolded refolds only slowly.
 */
import { buildPeptide, ALPHA_HELIX, BACKBONE } from '../chem/peptide.js';
import { sub, dot, cross, length } from '../chem/vec.js';

export const R = 0.0083145;           // kJ/(mol·K)
const T_REF = 270;                    // sets the depth of the Ramachandran wells (RT_REF ln of the weights)
/**
 * Ramachandran wells: centre (°), width σ (°), weight. The "bridge" is the pass between the α and
 * β regions (barrier ≈ 8 kJ/mol, as in alanine); elsewhere the floor keeps forbidden regions high.
 */
export const RAMACHANDRAN = {
  floor: 2e-4,                        // RT ln(1/floor) ≈ 21 kJ/mol for forbidden regions
  wells: [
    { name: 'alpha', phi: -63, psi: -43, sigma: 14, weight: 1 },
    { name: 'beta', phi: -120, psi: 130, sigma: 24, weight: 1 },
    { name: 'ppII', phi: -70, psi: 145, sigma: 18, weight: 1 },
    { name: 'bridge', phi: -85, psi: 60, sigma: 22, weight: 0.3 },
  ],
};
export const HBOND_ENERGY = 9;        // kJ/mol for a perfect N–H···O bond (effective: no water in the model)
export const HB_R = [2.0, 2.6];       // full strength below, none above (H···O, Å)
const HB_ANGLE = [110, 150];          // none below, full above (N–H···O, °)
export const STERIC_K = 40;           // kJ/(mol·Å²)
export const WALL_K = 200;            // kJ/(mol·Å²)
export const WALL_MARGIN = 0.5;       // Å: atom centres are pushed back this far from the chamber walls
/** Closest allowed approach (Å) of two atoms of residues ≥ 2 apart, by element pair. */
export const CONTACT = { CC: 3.0, CN: 2.9, CO: 2.8, NN: 2.8, NO: 2.6, OO: 2.7, CH: 2.3, HN: 2.2, HO: 1.75, HH: 1.8 };

export const wrap = a => ((((a + 180) % 360) + 360) % 360) - 180;
const switchDown = (x, [a, b]) => (x <= a ? 1 : x >= b ? 0 : 0.5 * (1 + Math.cos((Math.PI * (x - a)) / (b - a))));

/** Ramachandran energy of one residue. */
export function ramachandranEnergy(phi, psi) {
  let sum = RAMACHANDRAN.floor;
  for (const w of RAMACHANDRAN.wells) {
    const dp = wrap(phi - w.phi), ds = wrap(psi - w.psi);
    sum += w.weight * Math.exp(-(dp * dp + ds * ds) / (2 * w.sigma * w.sigma));
  }
  return -R * T_REF * Math.log(sum);
}

/** Whether a residue's φ / ψ lie in the helical region. */
export const isHelical = (phi, psi) => Math.hypot(wrap(phi - ALPHA_HELIX.phi), wrap(psi - ALPHA_HELIX.psi)) < 35;

/**
 * Strength 0..1 of a hydrogen bond from H···O distance and N–H···O angle; also its geometry.
 * @param n, h, o  positions
 */
export function hydrogenBondStrength(n, h, o) {
  const ho = sub(o, h), hn = sub(n, h);
  const r = length(ho);
  if (r >= HB_R[1]) return { strength: 0, length: r, angle: 0 };
  const angle = (Math.acos(Math.max(-1, Math.min(1, dot(ho, hn) / (r * length(hn))))) * 180) / Math.PI;
  return { strength: switchDown(r, HB_R) * (1 - switchDown(angle, HB_ANGLE)), length: r, angle };
}

/**
 * Rotation (row-major 3×3) that best maps points `moving` onto `fixed` after both are centred
 * (Kabsch, via Horn's quaternion method). Arrays of equal length of [x, y, z].
 */
export function bestRotation(moving, fixed) {
  const cm = centroid(moving), cf = centroid(fixed);
  const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let k = 0; k < moving.length; k++) {
    const a = sub(moving[k], cm), b = sub(fixed[k], cf);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) S[i][j] += a[i] * b[j];
  }
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = S;
  const N = [
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
  ];
  const [q0, q1, q2, q3] = largestEigenvector(N);
  return [
    [q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
    [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
    [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3],
  ];
}

export function centroid(points) {
  const c = [0, 0, 0];
  for (const p of points) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
  return [c[0] / points.length, c[1] / points.length, c[2] / points.length];
}

const applyRotation = (M, v) => [
  M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
  M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
  M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2],
];

/** Eigenvector of the largest eigenvalue of a symmetric 4×4 matrix (cyclic Jacobi). */
function largestEigenvector(A) {
  const a = A.map(row => [...row]);
  const V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 30; sweep++) {
    let off = 0;
    for (let p = 0; p < 3; p++) for (let q = p + 1; q < 4; q++) off += a[p][q] * a[p][q];
    if (off < 1e-20) break;
    for (let p = 0; p < 3; p++) {
      for (let q = p + 1; q < 4; q++) {
        if (Math.abs(a[p][q]) < 1e-30) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < 4; k++) {
          const akp = a[k][p], akq = a[k][q];
          a[k][p] = c * akp - s * akq;
          a[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < 4; k++) {
          const apk = a[p][k], aqk = a[q][k];
          a[p][k] = c * apk - s * aqk;
          a[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < 4; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s * vkq;
          V[k][q] = s * vkp + c * vkq;
        }
      }
    }
  }
  let best = 0;
  for (let k = 1; k < 4; k++) if (a[k][k] > a[best][best]) best = k;
  return [V[0][best], V[1][best], V[2][best], V[3][best]];
}

const RAD = Math.PI / 180;

/**
 * Writes atom positions (flat [x0, y0, z0, x1, …], same order and geometry as buildPeptide) for
 * the given dihedrals into `out`, without allocating: the simulation calls this for every trial.
 */
export function buildPositions(residues, phi, psi, out, omega = ALPHA_HELIX.omega) {
  const B = BACKBONE;
  let w = 0; // write index (atoms)
  const put = (x, y, z) => { out[3 * w] = x; out[3 * w + 1] = y; out[3 * w + 2] = z; return w++; };
  // NeRF: D from A, B, C with |CD| = bond, angle BCD, dihedral ABCD; returns into tmp
  const tmp = [0, 0, 0];
  const place = (a, b, c, bond, angle, torsion) => {
    let bcx = out[3 * c] - out[3 * b], bcy = out[3 * c + 1] - out[3 * b + 1], bcz = out[3 * c + 2] - out[3 * b + 2];
    const lbc = Math.hypot(bcx, bcy, bcz); bcx /= lbc; bcy /= lbc; bcz /= lbc;
    const abx = out[3 * b] - out[3 * a], aby = out[3 * b + 1] - out[3 * a + 1], abz = out[3 * b + 2] - out[3 * a + 2];
    let nx = aby * bcz - abz * bcy, ny = abz * bcx - abx * bcz, nz = abx * bcy - aby * bcx;
    const ln = Math.hypot(nx, ny, nz); nx /= ln; ny /= ln; nz /= ln;
    const mx = ny * bcz - nz * bcy, my = nz * bcx - nx * bcz, mz = nx * bcy - ny * bcx;
    const t = angle * RAD, p = torsion * RAD;
    const d0 = -bond * Math.cos(t), d1 = bond * Math.sin(t) * Math.cos(p), d2 = bond * Math.sin(t) * Math.sin(p);
    tmp[0] = out[3 * c] + bcx * d0 + mx * d1 + nx * d2;
    tmp[1] = out[3 * c + 1] + bcy * d0 + my * d1 + ny * d2;
    tmp[2] = out[3 * c + 2] + bcz * d0 + mz * d1 + nz * d2;
    return tmp;
  };
  let prevN = -1, prevCA = -1, prevC = -1;
  for (let i = 0; i < residues; i++) {
    let n, ca, c;
    if (i === 0) {
      n = put(0, 0, 0);
      ca = put(B.NCA, 0, 0);
      c = put(B.NCA - B.CAC * Math.cos(B.N_CA_C * RAD), B.CAC * Math.sin(B.N_CA_C * RAD), 0);
    } else {
      n = put(...place(prevN, prevCA, prevC, B.CN, B.CA_C_N, psi[i - 1]));
      ca = put(...place(prevCA, prevC, n, B.NCA, B.C_N_CA, omega));
      c = put(...place(prevC, n, ca, B.CAC, B.N_CA_C, phi[i]));
    }
    put(...place(n, ca, c, B.CO, B.CA_C_O, psi[i] + 180)); // O
    if (i > 0) { // amide H on the bisector
      let ux = out[3 * n] - out[3 * prevC], uy = out[3 * n + 1] - out[3 * prevC + 1], uz = out[3 * n + 2] - out[3 * prevC + 2];
      const lu = Math.hypot(ux, uy, uz); ux /= lu; uy /= lu; uz /= lu;
      let vx = out[3 * n] - out[3 * ca], vy = out[3 * n + 1] - out[3 * ca + 1], vz = out[3 * n + 2] - out[3 * ca + 2];
      const lv = Math.hypot(vx, vy, vz); vx /= lv; vy /= lv; vz /= lv;
      let hx = ux + vx, hy = uy + vy, hz = uz + vz;
      const lh = Math.hypot(hx, hy, hz) / B.NH;
      put(out[3 * n] + hx / lh, out[3 * n + 1] + hy / lh, out[3 * n + 2] + hz / lh);
    } else {
      for (const t of [60, 180, -60]) put(...place(c, ca, n, B.NH, B.CA_N_H, t));
    }
    { // Cβ (see buildPeptide)
      const bx = out[3 * ca] - out[3 * n], by = out[3 * ca + 1] - out[3 * n + 1], bz = out[3 * ca + 2] - out[3 * n + 2];
      const cx = out[3 * c] - out[3 * ca], cy = out[3 * c + 1] - out[3 * ca + 1], cz = out[3 * c + 2] - out[3 * ca + 2];
      const ax = by * cz - bz * cy, ay = bz * cx - bx * cz, az = bx * cy - by * cx;
      const dx = -0.58273431 * ax + 0.56802827 * bx - 0.54067466 * cx;
      const dy = -0.58273431 * ay + 0.56802827 * by - 0.54067466 * cy;
      const dz = -0.58273431 * az + 0.56802827 * bz - 0.54067466 * cz;
      const l = Math.hypot(dx, dy, dz) / B.CACB;
      put(out[3 * ca] + dx / l, out[3 * ca + 1] + dy / l, out[3 * ca + 2] + dz / l);
    }
    if (i === residues - 1) put(...place(n, ca, c, B.CO, B.CA_C_OXT, psi[i])); // OXT
    prevN = n; prevCA = ca; prevC = c;
  }
  return out;
}

/**
 * The chain at a temperature. `coords` (flat x, y, z per atom, same order as buildPeptide().atoms)
 * follow the chain without turning or drifting as a whole, centred in the chamber.
 */
export class PeptideSimulation {
  temperature = 300;      // K
  hbondEnergy = HBOND_ENERGY;
  #step = 15;             // ° size of trial moves, adapted to ~40 % acceptance
  #accepted = 0;
  #tried = 0;

  /**
   * @param residues     chain length
   * @param halfExtents  chamber half sizes (Å), for the walls
   * @param random       () → [0, 1)
   */
  constructor(residues, halfExtents, random = Math.random) {
    Object.assign(this, { residues, halfExtents, random });
    this.topology = buildPeptide(residues); // atom names and covalent bonds never change
    const { atoms, bonds } = this.topology;
    this.count = atoms.length;
    this.raw = new Float64Array(3 * this.count);      // builder frame
    this.coords = new Float64Array(3 * this.count);   // chamber frame
    this.trial = new Float64Array(3 * this.count);
    this.trialCoords = new Float64Array(3 * this.count);
    const partner = k => bonds.find(b => b.includes(k)).find(i => i !== k);
    this.amides = atoms.flatMap((a, k) => (a.name === 'H' ? [{ h: k, n: partner(k), residue: a.residue }] : []));
    this.carbonyls = atoms.flatMap((a, k) => (a.name === 'O' ? [{ o: k, residue: a.residue }] : []));
    // steric pairs: residues ≥ 2 apart (donor / acceptor H···O pairs use the closer HO contact)
    const pairs = [];
    for (let i = 0; i < atoms.length; i++)
      for (let j = i + 1; j < atoms.length; j++)
        if (Math.abs(atoms[i].residue - atoms[j].residue) >= 2) pairs.push([i, j, CONTACT[[atoms[i].symbol, atoms[j].symbol].sort().join('')]]);
    this.pairI = Int32Array.from(pairs, p => p[0]);
    this.pairJ = Int32Array.from(pairs, p => p[1]);
    this.pairD = Float64Array.from(pairs, p => p[2]);
    this.reset();
  }

  /** Back to the ideal α-helix, lying along x. */
  reset() {
    this.phi = Array(this.residues).fill(ALPHA_HELIX.phi);
    this.psi = Array(this.residues).fill(ALPHA_HELIX.psi);
    buildPositions(this.residues, this.phi, this.psi, this.raw);
    this.rotation = helixFrameRotation(this.raw, this.topology);
    this.#toChamber(this.raw, this.coords);
    this.energy = this.#energy(this.coords, this.phi, this.psi);
  }

  /** Sets all dihedrals at once (one per residue); the chain keeps its place and orientation. */
  setDihedrals(phi, psi) {
    const before = this.positions;
    this.phi = [...phi];
    this.psi = [...psi];
    buildPositions(this.residues, this.phi, this.psi, this.raw);
    const raw = [];
    for (let k = 0; k < this.count; k++) raw.push(this.#at(this.raw, k));
    this.rotation = bestRotation(raw, before);
    this.#toChamber(this.raw, this.coords);
    this.energy = this.#energy(this.coords, this.phi, this.psi);
  }

  /** Builder-frame positions → chamber: centred, turned by the current rotation. */
  #toChamber(raw, out) {
    let cx = 0, cy = 0, cz = 0;
    for (let k = 0; k < this.count; k++) { cx += raw[3 * k]; cy += raw[3 * k + 1]; cz += raw[3 * k + 2]; }
    cx /= this.count; cy /= this.count; cz /= this.count;
    const [[a, b, c], [d, e, f], [g, h, i]] = this.rotation;
    for (let k = 0; k < this.count; k++) {
      const x = raw[3 * k] - cx, y = raw[3 * k + 1] - cy, z = raw[3 * k + 2] - cz;
      out[3 * k] = a * x + b * y + c * z;
      out[3 * k + 1] = d * x + e * y + f * z;
      out[3 * k + 2] = g * x + h * y + i * z;
    }
    return out;
  }

  /** Total energy of chamber coordinates with the given dihedrals. */
  #energy(p, phi, psi) {
    let e = 0;
    for (let i = 1; i < this.residues - 1; i++) e += ramachandranEnergy(phi[i], psi[i]);
    const { pairI, pairJ, pairD } = this;
    for (let k = 0; k < pairI.length; k++) {
      const i = 3 * pairI[k], j = 3 * pairJ[k], d0 = pairD[k];
      const dx = p[i] - p[j], dy = p[i + 1] - p[j + 1], dz = p[i + 2] - p[j + 2];
      const d2 = dx * dx + dy * dy + dz * dz;
      if (d2 < d0 * d0) { const d = Math.sqrt(d2); e += STERIC_K * (d0 - d) * (d0 - d); }
    }
    e -= this.hbondEnergy * this.#hydrogenBondSum(p);
    const hx = this.halfExtents[0] - WALL_MARGIN, hy = this.halfExtents[1] - WALL_MARGIN, hz = this.halfExtents[2] - WALL_MARGIN;
    for (let k = 0; k < this.count; k++) {
      const ox = Math.abs(p[3 * k]) - hx, oy = Math.abs(p[3 * k + 1]) - hy, oz = Math.abs(p[3 * k + 2]) - hz;
      if (ox > 0) e += WALL_K * ox * ox;
      if (oy > 0) e += WALL_K * oy * oy;
      if (oz > 0) e += WALL_K * oz * oz;
    }
    return e;
  }

  #hydrogenBondSum(p) {
    let sum = 0;
    const far = HB_R[1] * HB_R[1];
    for (const { h, n, residue } of this.amides) {
      for (const { o, residue: r } of this.carbonyls) {
        if (Math.abs(residue - r) < 3) continue;
        const dx = p[3 * o] - p[3 * h], dy = p[3 * o + 1] - p[3 * h + 1], dz = p[3 * o + 2] - p[3 * h + 2];
        if (dx * dx + dy * dy + dz * dz >= far) continue;
        sum += hydrogenBondStrength(this.#at(p, n), this.#at(p, h), this.#at(p, o)).strength;
      }
    }
    return sum;
  }

  #at(p, k) { return [p[3 * k], p[3 * k + 1], p[3 * k + 2]]; }

  /** A trial move of the dihedrals that move the chain: ψ of residues 1 … n−1, φ of residues 2 … n. */
  #pickMove() {
    const phi = [...this.phi], psi = [...this.psi];
    const delta = (this.random() * 2 - 1) * this.#step;
    const k = Math.floor(this.random() * (this.residues - 1)); // between residues k + 1 and k + 2
    const kind = this.random();
    if (kind < 0.4) psi[k] = wrap(psi[k] + delta);
    else if (kind < 0.8) phi[k + 1] = wrap(phi[k + 1] + delta);
    else { // crankshaft: turn ψ(k) and φ(k + 1) oppositely, so the rest of the chain hardly moves
      psi[k] = wrap(psi[k] + delta);
      phi[k + 1] = wrap(phi[k + 1] - delta);
    }
    return { phi, psi };
  }

  /** Runs `moves` trial moves, then re-aligns the chain to where it was (no turning as a whole). */
  run(moves) {
    const kT = R * Math.max(this.temperature, 1e-3);
    const before = this.positions;
    for (let m = 0; m < moves; m++) {
      const { phi, psi } = this.#pickMove();
      buildPositions(this.residues, phi, psi, this.trial);
      this.#toChamber(this.trial, this.trialCoords);
      const e = this.#energy(this.trialCoords, phi, psi);
      this.#tried++;
      if (e <= this.energy || this.random() < Math.exp(-(e - this.energy) / kT)) {
        this.phi = phi; this.psi = psi; this.energy = e;
        [this.raw, this.trial] = [this.trial, this.raw];
        [this.coords, this.trialCoords] = [this.trialCoords, this.coords];
        this.#accepted++;
      }
    }
    // keep acceptance near 40 %: small steps when cold, large when hot
    if (this.#tried >= 200) {
      const rate = this.#accepted / this.#tried;
      this.#step = Math.min(40, Math.max(2, this.#step * (rate > 0.4 ? 1.15 : 0.87)));
      this.#accepted = this.#tried = 0;
    }
    // overlay the new chain on the old one, so it does not turn or drift as a whole
    const raw = [];
    for (let k = 0; k < this.count; k++) raw.push(this.#at(this.raw, k));
    this.rotation = bestRotation(raw, before);
    this.#toChamber(this.raw, this.coords);
    this.energy = this.#energy(this.coords, this.phi, this.psi);
    return this.coords;
  }

  /** Positions as [x, y, z] arrays. */
  get positions() {
    const list = [];
    for (let k = 0; k < this.count; k++) list.push(this.#at(this.coords, k));
    return list;
  }

  /** Share of the inner residues (2 … n−1) whose φ / ψ are helical. */
  get helicity() {
    let helical = 0;
    for (let i = 1; i < this.residues - 1; i++) if (isHelical(this.phi[i], this.psi[i])) helical++;
    return helical / (this.residues - 2);
  }

  /**
   * All N–H···O contacts with strength > 0, with their geometry: of the current chain, or of
   * other positions of the same atoms ([x, y, z] per atom, e.g. what is drawn).
   */
  contacts(positions = null) {
    const at = positions ? k => positions[k] : k => this.#at(this.coords, k);
    const list = [];
    for (const { h, n, residue } of this.amides) {
      for (const { o, residue: r } of this.carbonyls) {
        if (Math.abs(residue - r) < 3) continue;
        const bond = hydrogenBondStrength(at(n), at(h), at(o));
        if (bond.strength > 0) list.push({ donor: n, hydrogen: h, acceptor: o, donorResidue: residue, acceptorResidue: r, ...bond });
      }
    }
    return list;
  }
}

/** Rotation turning the helix axis of builder-frame positions onto +x. */
function helixFrameRotation(raw, topology) {
  const ca = topology.atoms.flatMap((a, k) => (a.name === 'CA' ? [[raw[3 * k], raw[3 * k + 1], raw[3 * k + 2]]] : []));
  const p0 = ca[0], p1 = ca[1], p2 = ca[2], p3 = ca[3];
  const b1 = [p0[0] - 2 * p1[0] + p2[0], p0[1] - 2 * p1[1] + p2[1], p0[2] - 2 * p1[2] + p2[2]];
  const b2 = [p1[0] - 2 * p2[0] + p3[0], p1[1] - 2 * p2[1] + p3[1], p1[2] - 2 * p2[2] + p3[2]];
  let d = cross(b1, b2);
  const l = length(d);
  d = [d[0] / l, d[1] / l, d[2] / l];
  if (dot(d, sub(p2, p1)) < 0) d = [-d[0], -d[1], -d[2]];
  // orthonormal frame with d as the new x
  const helper = Math.abs(d[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0];
  let y = sub(helper, d.map(v => v * dot(helper, d)));
  const ly = length(y);
  y = y.map(v => v / ly);
  const z = cross(d, y);
  return [d, y, z]; // rows: new x, y, z axes
}

/**
 * Hydrogen bonds as a student should see them: a bond appears when its strength passes 0.5 and
 * disappears below 0.15, so it does not flicker at the threshold.
 */
export class HydrogenBondTracker {
  #formed = new Set();
  static key = c => `${c.hydrogen}-${c.acceptor}`;

  update(contacts) {
    const next = new Set();
    for (const c of contacts) {
      const key = HydrogenBondTracker.key(c);
      if (c.strength > 0.5 || (c.strength > 0.15 && this.#formed.has(key))) next.add(key);
    }
    this.#formed = next;
    return contacts.filter(c => next.has(HydrogenBondTracker.key(c)));
  }

  clear() { this.#formed.clear(); }
}
