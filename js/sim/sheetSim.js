/**
 * β-sheets: several poly-alanine strands side by side, held together by N–H···O=C hydrogen bonds
 * between neighbouring strands, moving at a chosen temperature. DOM-free.
 *
 * Same energy as the α-helix (sim/peptideSim.js): Ramachandran wells, hydrogen bonds from the
 * positions, steric repulsion, chamber walls. The strands are separate chains (in a real protein
 * they are joined by turns and loops), so besides the φ / ψ moves of each strand the Monte Carlo
 * also turns and shifts whole strands. Only the energy terms of the strand that moves are
 * recomputed for a trial.
 *
 * The ideal sheet is not typed in by hand: each strand is built with the textbook φ / ψ and laid
 * next to the previous one, then its position is refined until its hydrogen bonds are as good as
 * they get. The bonds of that ideal sheet are the "sheet bonds" in the table.
 */
import { buildPeptide } from '../chem/peptide.js';
import { sub, cross, dot, normalize } from '../chem/vec.js';
import {
  buildPositions, ramachandranEnergy, hydrogenBondStrength, bestRotation, R, HB_R,
  CONTACT, STERIC_K, WALL_K, WALL_MARGIN, wrap,
} from './peptideSim.js';

/** Backbone dihedrals of β-strands, degrees. */
export const BETA_STRAND = {
  antiparallel: { phi: -139, psi: 135 },
  parallel: { phi: -119, psi: 113 },
};

/** Whether a residue's φ / ψ lie in the extended (β) region of the Ramachandran plot. */
export const isExtended = (phi, psi) => wrap(phi) < -90 && (wrap(psi) > 90 || wrap(psi) < -150);

const STRAND_NAMES = 'ABCDEFGH';
const STEP_LIMITS = { dihedral: [2, 40], turn: [0.3, 15], shift: [0.03, 1] }; // °, °, Å
const MOVE_SHARE = { dihedral: 0.7, turn: 0.15 }; // the rest: shift
/**
 * Loops that join the strands in a protein are not built; each is a tether between the Cα atoms
 * it joins, free up to its length in the ideal sheet plus this slack (Å), harmonic beyond.
 * Antiparallel: tight hairpin turns; parallel: long crossover connections (in proteins often a helix).
 */
export const LINK_SLACK = { hairpin: 1, crossover: 2 };
export const LINK_K = 20; // kJ/(mol·Å²)
/**
 * Effective energy of a hydrogen bond in a sheet, kJ/mol. Higher than in the helix (9): it also
 * stands in for what holds strands together in a protein besides hydrogen bonds and is left out
 * here (side chains packing against each other and against the rest of the protein). With 9, the
 * strands fall apart below room temperature.
 */
export const SHEET_HBOND_ENERGY = 12;

/**
 * Atoms and covalent bonds of `strands` chains of `residues` each. Residue numbers run on over the
 * strands (1 … strands × residues), so a residue is identified by one number; `chain` (0, 1, …),
 * `local` (1 … residues) and `label` ("A1", "B3", …) say where it is.
 */
export function sheetTopology(strands, residues) {
  const one = buildPeptide(residues);
  const atoms = [], bonds = [];
  for (let c = 0; c < strands; c++) {
    const offset = atoms.length;
    for (const a of one.atoms)
      atoms.push({ symbol: a.symbol, name: a.name, chain: c, local: a.residue, residue: c * residues + a.residue, label: `${STRAND_NAMES[c]}${a.residue}` });
    for (const [i, j] of one.bonds) bonds.push([i + offset, j + offset]);
  }
  return { atoms, bonds, residues: strands * residues, chains: strands, perChain: one.atoms.length };
}

const multiply = (A, B) => A.map(row => [0, 1, 2].map(j => row[0] * B[0][j] + row[1] * B[1][j] + row[2] * B[2][j]));
const apply = (M, v) => [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2], M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]];
/** Rotation by `angle` (°) about unit vector `k` (Rodrigues), row-major 3×3. */
function axisRotation([x, y, z], angle) {
  const a = (angle * Math.PI) / 180, c = Math.cos(a), s = Math.sin(a), t = 1 - c;
  return [
    [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
    [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
    [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
  ];
}

/**
 * The sheet at a temperature. `coords` (flat x, y, z per atom, in topology order) are centred in the
 * chamber; the sheet does not turn or drift as a whole. Strands run along x, lie next to each other
 * along y (the sheet faces the viewer), and their side chains point to the front and back (± z).
 */
export class SheetSimulation {
  temperature = 300;      // K
  hbondEnergy = SHEET_HBOND_ENERGY;
  #steps = { dihedral: 15, turn: 4, shift: 0.3 };
  #accepted = { dihedral: 0, turn: 0, shift: 0 };
  #tried = { dihedral: 0, turn: 0, shift: 0 };

  /**
   * @param options  { strands, residues, parallel, halfExtents }
   * @param random   () → [0, 1)
   */
  constructor({ strands, residues, parallel, halfExtents }, random = Math.random) {
    Object.assign(this, { strands, residues, parallel, halfExtents, random });
    this.topology = sheetTopology(strands, residues);
    const { atoms, perChain } = this.topology;
    this.per = perChain;
    this.count = atoms.length;
    this.coords = new Float64Array(3 * this.count);
    this.raw = Array.from({ length: strands }, () => new Float64Array(3 * perChain)); // builder frame, per strand
    this.trialRaw = new Float64Array(3 * perChain);
    this.trialChain = new Float64Array(3 * perChain);

    // Per-strand tables, in local atom indices (every strand has the same atoms).
    const local = atoms.slice(0, perChain);
    const partner = k => this.topology.bonds.find(b => b.includes(k)).find(i => i !== k);
    this.amides = local.flatMap((a, k) => (a.name === 'H' ? [{ h: k, n: partner(k), local: a.local }] : []));
    this.carbonyls = local.flatMap((a, k) => (a.name === 'O' ? [{ o: k, local: a.local }] : []));
    const contact = (a, b) => CONTACT[[a.symbol, b.symbol].sort().join('')];
    this.contactD = new Float64Array(perChain * perChain); // closest approach of local atoms i, j on different strands
    for (let i = 0; i < perChain; i++) for (let j = 0; j < perChain; j++) this.contactD[i * perChain + j] = contact(local[i], local[j]);
    const intra = [];
    for (let i = 0; i < perChain; i++)
      for (let j = i + 1; j < perChain; j++) if (Math.abs(local[i].local - local[j].local) >= 2) intra.push([i, j]);
    this.intraI = Int32Array.from(intra, p => p[0]);
    this.intraJ = Int32Array.from(intra, p => p[1]);

    this.ca = [];  // local atom index of Cα, by residue (1 … residues)
    local.forEach((a, k) => { if (a.name === 'CA') this.ca[a.local] = k; });
    this.links = [];
    this.ideal = idealSheet(this);
    this.reset();
    // the end of each strand is joined to the start of the next
    const kind = parallel ? 'crossover' : 'hairpin';
    for (let c = 0; c + 1 < strands; c++) {
      const i = c * perChain + this.ca[residues], j = (c + 1) * perChain + this.ca[1];
      const ideal = Math.hypot(...[0, 1, 2].map(k => this.coords[3 * i + k] - this.coords[3 * j + k]));
      this.links.push({ chains: [c, c + 1], atoms: [i, j], residues: [residues, 1], kind, max: ideal + LINK_SLACK[kind] });
    }
    this.#recomputeEnergy();
    this.native = this.contacts().filter(c => c.strength > 0.5).map(c => ({ ...c }));
  }

  /** Back to the ideal sheet. */
  reset() {
    this.phi = this.ideal.phi.map(a => [...a]);
    this.psi = this.ideal.psi.map(a => [...a]);
    this.poses = this.ideal.poses.map(({ R: M, t }) => ({ R: M.map(r => [...r]), t: [...t] }));
    for (let c = 0; c < this.strands; c++) {
      buildPositions(this.residues, this.phi[c], this.psi[c], this.raw[c]);
      this.place(this.raw[c], this.poses[c], this.coords, c * this.per);
    }
    this.#recomputeEnergy();
  }

  /** Writes strand atoms (builder frame `raw`) turned and moved by `pose` into `out` from atom `offset`. */
  place(raw, { R: M, t }, out, offset = 0) {
    const n = this.per;
    let cx = 0, cy = 0, cz = 0;
    for (let k = 0; k < n; k++) { cx += raw[3 * k]; cy += raw[3 * k + 1]; cz += raw[3 * k + 2]; }
    cx /= n; cy /= n; cz /= n;
    const [[a, b, c], [d, e, f], [g, h, i]] = M;
    for (let k = 0; k < n; k++) {
      const x = raw[3 * k] - cx, y = raw[3 * k + 1] - cy, z = raw[3 * k + 2] - cz, w = 3 * (offset + k);
      out[w] = a * x + b * y + c * z + t[0];
      out[w + 1] = d * x + e * y + f * z + t[1];
      out[w + 2] = g * x + h * y + i * z + t[2];
    }
    return out;
  }

  /**
   * Energy terms within strand c: Ramachandran, steric, hydrogen bonds ≥ 3 residues apart, walls.
   * P: flat coordinates of the strand alone.
   */
  intraEnergy(c, P, phi = this.phi[c], psi = this.psi[c]) {
    let e = 0;
    for (let i = 1; i < this.residues - 1; i++) e += ramachandranEnergy(phi[i], psi[i]);
    const { intraI, intraJ, contactD, per } = this;
    for (let k = 0; k < intraI.length; k++) {
      const i = intraI[k], j = intraJ[k], d0 = contactD[i * per + j];
      const dx = P[3 * i] - P[3 * j], dy = P[3 * i + 1] - P[3 * j + 1], dz = P[3 * i + 2] - P[3 * j + 2];
      const d2 = dx * dx + dy * dy + dz * dz;
      if (d2 < d0 * d0) { const d = Math.sqrt(d2); e += STERIC_K * (d0 - d) * (d0 - d); }
    }
    let hb = 0;
    for (const a of this.amides)
      for (const b of this.carbonyls) if (Math.abs(a.local - b.local) >= 3) hb += this.#strength(P, 0, a, P, 0, b);
    e -= this.hbondEnergy * hb;
    return e + this.wallEnergy(P);
  }

  /** Energy of the atoms in P (flat) pushing into the chamber walls. */
  wallEnergy(P) {
    const hx = this.halfExtents[0] - WALL_MARGIN, hy = this.halfExtents[1] - WALL_MARGIN, hz = this.halfExtents[2] - WALL_MARGIN;
    let e = 0;
    for (let k = 0; k < P.length / 3; k++) {
      const ox = Math.abs(P[3 * k]) - hx, oy = Math.abs(P[3 * k + 1]) - hy, oz = Math.abs(P[3 * k + 2]) - hz;
      if (ox > 0) e += WALL_K * ox * ox;
      if (oy > 0) e += WALL_K * oy * oy;
      if (oz > 0) e += WALL_K * oz * oz;
    }
    return e;
  }

  /**
   * Energy terms between strand c (atoms P, flat, alone) and strand d (in Q from atom `offset`):
   * steric, hydrogen bonds, the loop joining them.
   */
  interEnergy(c, P, d, Q, offset) {
    const { per, contactD } = this;
    let e = 0;
    for (const link of this.links) {
      const side = link.chains[0] === c && link.chains[1] === d ? 0 : link.chains[0] === d && link.chains[1] === c ? 1 : -1;
      if (side < 0) continue;
      const i = 3 * (link.atoms[side] - c * per), j = 3 * (link.atoms[1 - side] - d * per + offset);
      const r = Math.hypot(P[i] - Q[j], P[i + 1] - Q[j + 1], P[i + 2] - Q[j + 2]);
      if (r > link.max) e += LINK_K * (r - link.max) * (r - link.max);
    }
    for (let i = 0; i < per; i++) {
      const px = P[3 * i], py = P[3 * i + 1], pz = P[3 * i + 2];
      for (let j = 0; j < per; j++) {
        const d0 = contactD[i * per + j], w = 3 * (offset + j);
        const dx = px - Q[w], dy = py - Q[w + 1], dz = pz - Q[w + 2];
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d0 * d0) { const d = Math.sqrt(d2); e += STERIC_K * (d0 - d) * (d0 - d); }
      }
    }
    let hb = 0;
    for (const a of this.amides) for (const b of this.carbonyls) hb += this.#strength(P, 0, a, Q, offset, b);
    for (const a of this.amides) for (const b of this.carbonyls) hb += this.#strength(Q, offset, a, P, 0, b);
    return e - this.hbondEnergy * hb;
  }

  /** Strength of N–H (amide a of the strand in A from atom offset oa) ··· O (carbonyl b in B from ob). */
  #strength(A, oa, a, B, ob, b) {
    const h = 3 * (oa + a.h), o = 3 * (ob + b.o);
    const dx = B[o] - A[h], dy = B[o + 1] - A[h + 1], dz = B[o + 2] - A[h + 2];
    if (dx * dx + dy * dy + dz * dz >= HB_R[1] * HB_R[1]) return 0;
    const n = 3 * (oa + a.n);
    return hydrogenBondStrength([A[n], A[n + 1], A[n + 2]], [A[h], A[h + 1], A[h + 2]], [B[o], B[o + 1], B[o + 2]]).strength;
  }

  #chain(c) { return this.coords.subarray(3 * c * this.per, 3 * (c + 1) * this.per); }

  #recomputeEnergy() {
    this.intra = Array.from({ length: this.strands }, (_, c) => this.intraEnergy(c, this.#chain(c)));
    this.inter = Array.from({ length: this.strands }, () => Array(this.strands).fill(0));
    for (let c = 0; c < this.strands; c++)
      for (let d = c + 1; d < this.strands; d++) this.inter[c][d] = this.inter[d][c] = this.interEnergy(c, this.#chain(c), d, this.coords, d * this.per);
    this.energy = this.intra.reduce((s, e) => s + e, 0) + this.inter.flat().reduce((s, e) => s + e, 0) / 2;
  }

  /** One trial move of strand c: new φ / ψ, pose and raw coordinates (or null when unchanged). */
  #pickMove(c) {
    const r = this.random();
    const kind = r < MOVE_SHARE.dihedral ? 'dihedral' : r < MOVE_SHARE.dihedral + MOVE_SHARE.turn ? 'turn' : 'shift';
    const step = this.#steps[kind], pose = this.poses[c];
    const delta = (this.random() * 2 - 1) * step;
    if (kind === 'dihedral') {
      const phi = [...this.phi[c]], psi = [...this.psi[c]];
      const k = Math.floor(this.random() * (this.residues - 1));
      const sort = this.random();
      if (sort < 0.4) psi[k] = wrap(psi[k] + delta);
      else if (sort < 0.8) phi[k + 1] = wrap(phi[k + 1] + delta);
      else { psi[k] = wrap(psi[k] + delta); phi[k + 1] = wrap(phi[k + 1] - delta); } // crankshaft
      buildPositions(this.residues, phi, psi, this.trialRaw);
      // keep the strand where it was: overlay the new shape on the old one
      const moving = [], fixed = [], now = this.#chain(c);
      for (let k = 0; k < this.per; k++) {
        moving.push([this.trialRaw[3 * k], this.trialRaw[3 * k + 1], this.trialRaw[3 * k + 2]]);
        fixed.push([now[3 * k], now[3 * k + 1], now[3 * k + 2]]);
      }
      return { kind, phi, psi, raw: this.trialRaw, pose: { R: bestRotation(moving, fixed), t: pose.t } };
    }
    if (kind === 'turn') {
      let axis;
      do axis = normalize([this.random() * 2 - 1, this.random() * 2 - 1, this.random() * 2 - 1]); while (!axis);
      return { kind, phi: this.phi[c], psi: this.psi[c], raw: this.raw[c], pose: { R: multiply(axisRotation(axis, delta), pose.R), t: pose.t } };
    }
    const t = pose.t.map(v => v + (this.random() * 2 - 1) * step);
    return { kind, phi: this.phi[c], psi: this.psi[c], raw: this.raw[c], pose: { R: pose.R, t } };
  }

  /**
   * Runs `moves` trial moves, then turns and moves the whole sheet back to where it was, unless that
   * would push atoms into the walls (a sheet that has come apart may then drift and turn a little).
   */
  run(moves) {
    const kT = R * Math.max(this.temperature, 1e-3);
    const before = this.positions;
    const inter = Array(this.strands).fill(0);
    for (let m = 0; m < moves; m++) {
      const c = Math.floor(this.random() * this.strands);
      const move = this.#pickMove(c);
      const P = this.place(move.raw, move.pose, this.trialChain);
      let delta = this.intraEnergy(c, P, move.phi, move.psi) - this.intra[c];
      const intra = delta + this.intra[c];
      for (let d = 0; d < this.strands; d++) {
        if (d === c) continue;
        inter[d] = this.interEnergy(c, P, d, this.coords, d * this.per);
        delta += inter[d] - this.inter[c][d];
      }
      this.#tried[move.kind]++;
      if (delta <= 0 || this.random() < Math.exp(-delta / kT)) {
        this.#accepted[move.kind]++;
        this.phi[c] = move.phi; this.psi[c] = move.psi; this.poses[c] = move.pose;
        if (move.kind === 'dihedral') [this.raw[c], this.trialRaw] = [this.trialRaw, this.raw[c]];
        this.coords.set(P, 3 * c * this.per);
        this.intra[c] = intra;
        for (let d = 0; d < this.strands; d++) if (d !== c) this.inter[c][d] = this.inter[d][c] = inter[d];
        this.energy += delta;
      }
    }
    // keep acceptance near 40 % for each kind of move
    for (const kind of Object.keys(this.#steps)) {
      if (this.#tried[kind] < 100) continue;
      const rate = this.#accepted[kind] / this.#tried[kind], [lo, hi] = STEP_LIMITS[kind];
      this.#steps[kind] = Math.min(hi, Math.max(lo, this.#steps[kind] * (rate > 0.4 ? 1.15 : 0.87)));
      this.#accepted[kind] = this.#tried[kind] = 0;
    }
    // overlay the whole sheet on where it was: it does not turn or drift as a whole
    const G = bestRotation(this.positions, before);
    const cm = centre(this.coords);
    const poses = this.poses.map(pose => ({ R: multiply(G, pose.R), t: apply(G, sub(pose.t, cm)) }));
    const moved = new Float64Array(this.coords.length);
    poses.forEach((pose, c) => this.place(this.raw[c], pose, moved, c * this.per));
    if (this.wallEnergy(moved) <= this.wallEnergy(this.coords) + kT) {
      this.poses = poses;
      this.coords = moved;
    }
    this.#recomputeEnergy();
    return this.coords;
  }

  /** Positions as [x, y, z] arrays. */
  get positions() {
    const list = [];
    for (let k = 0; k < this.count; k++) list.push([this.coords[3 * k], this.coords[3 * k + 1], this.coords[3 * k + 2]]);
    return list;
  }

  /** Share of the inner residues of all strands whose φ / ψ are extended (β). */
  get extended() {
    let n = 0;
    for (let c = 0; c < this.strands; c++)
      for (let i = 1; i < this.residues - 1; i++) if (isExtended(this.phi[c][i], this.psi[c][i])) n++;
    return n / (this.strands * (this.residues - 2));
  }

  /**
   * All N–H···O contacts with strength > 0 (between strands, or ≥ 3 residues apart within one),
   * with their geometry: of the current sheet, or of other positions of the same atoms.
   */
  contacts(positions = null) {
    const at = positions ? k => positions[k] : k => [this.coords[3 * k], this.coords[3 * k + 1], this.coords[3 * k + 2]];
    const { atoms } = this.topology, list = [];
    for (let c = 0; c < this.strands; c++) {
      for (const a of this.amides) {
        const h = c * this.per + a.h, n = c * this.per + a.n;
        for (let d = 0; d < this.strands; d++) {
          for (const b of this.carbonyls) {
            if (c === d && Math.abs(a.local - b.local) < 3) continue;
            const o = d * this.per + b.o;
            const bond = hydrogenBondStrength(at(n), at(h), at(o));
            if (bond.strength > 0) list.push({ donor: n, hydrogen: h, acceptor: o, donorResidue: atoms[h].residue, acceptorResidue: atoms[o].residue, ...bond });
          }
        }
      }
    }
    return list.sort((p, q) => p.acceptorResidue - q.acceptorResidue || p.donorResidue - q.donorResidue);
  }
}

function centre(flat) {
  const c = [0, 0, 0], n = flat.length / 3;
  for (let k = 0; k < n; k++) { c[0] += flat[3 * k]; c[1] += flat[3 * k + 1]; c[2] += flat[3 * k + 2]; }
  return c.map(v => v / n);
}

/**
 * Dihedrals and poses of the ideal sheet. The first strand lies along +x with the C=O of its
 * second residue pointing to +y; each further strand is laid next to the previous one, 4.4–5.2 Å
 * further along y (turned end over end for an antiparallel sheet), and moved until its hydrogen
 * bonds to the strands already placed are best.
 */
function idealSheet(sim) {
  const { strands, residues, parallel, per } = sim;
  const { phi: p, psi: s } = parallel ? BETA_STRAND.parallel : BETA_STRAND.antiparallel;
  const phi = Array.from({ length: strands }, () => Array(residues).fill(p));
  const psi = Array.from({ length: strands }, () => Array(residues).fill(s));
  const raw = buildPositions(residues, phi[0], psi[0], new Float64Array(3 * per));
  const atoms = sim.topology.atoms.slice(0, per);
  const at = (name, residue) => { const k = atoms.findIndex(a => a.name === name && a.local === residue); return [raw[3 * k], raw[3 * k + 1], raw[3 * k + 2]]; };

  // strand frame: u along the strand, w where the C=O of residue 2 points, u × w (side chains)
  const u = normalize(sub(at('CA', residues), at('CA', 1)));
  const co = sub(at('O', 2), at('C', 2));
  const w = normalize(sub(co, u.map(x => x * dot(co, u))));
  const frame = [u, w, cross(u, w)]; // rows: builder frame → sheet frame
  const flip = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]; // end over end, about the sheet normal (z)

  const poses = [{ R: frame, t: [0, 0, 0] }];
  const placed = new Float64Array(3 * per * strands);
  sim.raw[0].set(raw);
  const placeStrand = (k, pose) => sim.place(raw, pose, placed, k * per);
  placeStrand(0, poses[0]);
  const score = (k, pose) => {
    const P = sim.place(raw, pose, new Float64Array(3 * per));
    let e = 0;
    for (let d = 0; d < k; d++) e += sim.interEnergy(k, P, d, placed, d * per);
    return e;
  };
  for (let k = 1; k < strands; k++) {
    const turn = !parallel && k % 2 === 1 ? multiply(flip, frame) : frame;
    const y0 = poses[k - 1].t[1];
    let best = null;
    for (let shift = -3.5; shift <= 3.5; shift += 0.25) {
      for (let gap = 4.4; gap <= 5.21; gap += 0.2) {
        const pose = { R: turn, t: [poses[k - 1].t[0] + shift, y0 + gap, 0] };
        const e = score(k, pose);
        if (!best || e < best.e) best = { pose, e };
      }
    }
    // refine: small random turns and shifts, keep what lowers the energy
    let random = 12345 + k;
    const next = () => ((random = (random * 1103515245 + 12345) % 2147483648) / 2147483648);
    for (let it = 0; it < 4000; it++) {
      const size = it < 2000 ? 1 : 0.3;
      let pose;
      if (it % 2) {
        const axis = normalize([next() - 0.5, next() - 0.5, next() - 0.5]);
        pose = { R: multiply(axisRotation(axis, (next() * 2 - 1) * 3 * size), best.pose.R), t: best.pose.t };
      } else {
        pose = { R: best.pose.R, t: best.pose.t.map(v => v + (next() * 2 - 1) * 0.15 * size) };
      }
      const e = score(k, pose);
      if (e < best.e) best = { pose, e };
    }
    poses.push(best.pose);
    placeStrand(k, best.pose);
  }
  // centre the sheet
  const cm = centre(placed);
  for (const pose of poses) pose.t = sub(pose.t, cm);
  return { phi, psi, poses };
}
