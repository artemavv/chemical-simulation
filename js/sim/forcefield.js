/**
 * Simple classical force field for the molecules found by analyze(). DOM-free.
 *
 * Units: Å, amu, kJ/mol. The matching time unit is 100 fs (see simulation.js).
 *
 *  - Bonds: Morse curve with the tabulated length and bond energy, so bonds vibrate and can break.
 *  - Angles: harmonic in cos θ (k·(1 + cos θ) for linear atoms). Lone pairs squeeze the angles of
 *    sp³ atoms: 109.5° → 107° (one lone pair) → 104.5° (two).
 *  - sp² atoms with three neighbours: a term that keeps them planar.
 *  - Twist about bonds: a π bond costs V·sin²φ, where V is the π part of the bond energy (the p
 *    orbitals' overlap is ∝ cos φ); an sp³–sp³ single bond has only a small three-fold barrier.
 *  - Atoms that are not bonded neighbours repel softly when they come too close.
 *  - Chamber walls, and a weak spring that keeps each molecule near the place where it formed.
 *
 * Angle, planarity and twist terms are multiplied by a switch that goes to 0 as their bonds
 * stretch, so fragments of a broken molecule move freely and can also recombine.
 */
import { bondEnergy } from '../chem/bondData.js';
import { radiusAngstrom } from '../data/elements.js';
import { sub, dot, cross, length } from '../chem/vec.js';

const DEG = Math.PI / 180;
export const TETRAHEDRAL = Math.acos(-1 / 3) / DEG;
/** Bond angle at an sp³ atom by its number of lone pairs, degrees. */
export const SP3_ANGLE = [TETRAHEDRAL, 107, 104.5];

/** Morse width by bond order, 1/Å: gives realistic stretching force constants 2·D·a². */
const MORSE_WIDTH = { 1: 2.0, 2: 2.3, 3: 2.6 };
const FALLBACK_ENERGY = 300;
const ANGLE_K = 350;           // kJ/mol/rad²
const LINEAR_K = 200;
const PLANAR_K = 150;
const REPULSION = 300;         // kJ/mol at zero distance
const VDW_RADIUS = { H: 1.1, He: 1.4, C: 1.7, N: 1.55, O: 1.52, F: 1.47, Ne: 1.54, Cl: 1.75 };
const CONTACT = 0.85;          // repulsion starts at this fraction of the van der Waals distance
const WALL_K = 500;
const TETHER_K = 5;
/** Three-fold barrier of sp³–sp³ single bonds, kJ/mol (ethane 12, methylamine 8, methanol 4.5). */
const SINGLE_BARRIER = { 'C-C': 12, 'C-N': 8, 'C-O': 4.5 };
const OTHER_BARRIER = 5;

/** Stretch (Å beyond the bond length) at which a bond counts as intact again / as broken. */
export const REFORM_STRETCH = 0.45;
export const BREAK_STRETCH = 1.3;

/** 1 for a normal bond, 0 for a broken one, smooth in between. Returns [value, derivative]. */
export function bondSwitch(stretch) {
  if (stretch <= REFORM_STRETCH) return [1, 0];
  if (stretch >= BREAK_STRETCH) return [0, 0];
  const w = BREAK_STRETCH - REFORM_STRETCH;
  const t = (stretch - REFORM_STRETCH) / w;
  return [1 - t * t * (3 - 2 * t), (-6 * t * (1 - t)) / w];
}

/**
 * Twist energy about a group's axis, kJ/mol, as a function of the twist (radians) away from its
 * most stable arrangement.
 */
export function twistEnergy(group, twist) {
  return (group.barrier / 2) * (1 - Math.cos(group.fold * twist));
}

/** The π part of a multiple bond's energy: what is lost when a 90° twist removes one π overlap. */
function piEnergy(symbolA, symbolB, order) {
  const total = bondEnergy(symbolA, symbolB, order), rest = bondEnergy(symbolA, symbolB, order - 1);
  return total && rest ? total - rest : 250;
}

/**
 * Finds the bonds (or straight chains of bonds, as in allene) about which two bent ends can twist.
 * @returns [{ path, quads, pi, fold, barrier, sign }] — path: atom indices along the axis;
 *   quads: dihedrals [i, j, k, l]; energy barrier/2·(1 + sign·cos(fold·φ)) averaged over quads
 */
function findTwistGroups(symbols, info, neighbors, orderOf) {
  const groups = [];
  const isEnd = i => info[i].hybridization !== 'sp' && neighbors[i].length >= 2;
  for (let start = 0; start < symbols.length; start++) {
    if (!isEnd(start)) continue;
    for (const first of neighbors[start]) {
      const path = [start, first];
      while (info[path.at(-1)].hybridization === 'sp') {
        const next = neighbors[path.at(-1)].find(n => n !== path.at(-2));
        if (next == null) break;
        path.push(next);
      }
      const end = path.at(-1);
      if (!isEnd(end) || end < start) continue;
      const quads = [];
      for (const i of neighbors[start]) {
        if (i === path[1]) continue;
        for (const l of neighbors[end]) if (l !== path.at(-2)) quads.push([i, start, end, l]);
      }
      const orders = path.slice(1).map((p, k) => orderOf(path[k], p));
      const pi = orders.every(o => o === 2);
      let fold = 3, barrier = 0, sign = 1;
      if (pi) {
        // Planar for an odd number of double bonds (ethene), perpendicular for an even one (allene).
        fold = 2;
        sign = orders.length % 2 ? -1 : 1;
        barrier = Math.min(...orders.map((o, k) => piEnergy(symbols[path[k]], symbols[path[k + 1]], o)));
      } else if (path.length === 2 && info[start].hybridization === 'sp3' && info[end].hybridization === 'sp3') {
        barrier = SINGLE_BARRIER[[symbols[start], symbols[end]].sort().join('-')] ?? OTHER_BARRIER;
      }
      groups.push({ path, quads, pi, fold, barrier, sign });
    }
  }
  return groups;
}

export class ForceField {
  /**
   * @param {{id, symbol, position}[]} atoms
   * @param analysis    result of analyze() for these atoms
   * @param halfExtents chamber half-size
   */
  constructor(atoms, analysis, halfExtents) {
    const n = atoms.length;
    const index = new Map(atoms.map((a, i) => [a.id, i]));
    const symbols = atoms.map(a => a.symbol);
    const info = atoms.map(a => analysis.atoms.get(a.id));
    this.count = n;
    this.halfExtents = halfExtents;
    this.margin = symbols.map(radiusAngstrom);

    this.bonds = analysis.bonds.map(b => ({
      i: index.get(b.a), j: index.get(b.b), order: b.order, r0: b.length,
      depth: b.energy ?? FALLBACK_ENERGY, width: MORSE_WIDTH[b.order],
      s: 1, ds: 0, unit: [0, 0, 0], r: b.length,
    }));
    const bondAt = new Map();
    const neighbors = atoms.map(() => []);
    this.bonds.forEach((b, k) => {
      bondAt.set(`${b.i}|${b.j}`, k);
      bondAt.set(`${b.j}|${b.i}`, k);
      neighbors[b.i].push(b.j);
      neighbors[b.j].push(b.i);
    });
    this.neighbors = neighbors;
    const bondOf = (i, j) => bondAt.get(`${i}|${j}`);

    this.angles = [];
    this.planars = [];
    const excluded = new Map(); // "i|j" → bonds whose breaking switches the repulsion on
    for (let c = 0; c < n; c++) {
      const nb = neighbors[c];
      const { hybridization: h, lonePairs } = info[c];
      const linear = h === 'sp';
      const theta = h === 'sp2' ? 120 : h === 'sp3' ? SP3_ANGLE[Math.min(lonePairs, 2)] : 180;
      const sin2 = Math.sin(theta * DEG) ** 2;
      for (let p = 0; p < nb.length; p++) {
        for (let q = p + 1; q < nb.length; q++) {
          const bonds = [bondOf(c, nb[p]), bondOf(c, nb[q])];
          this.angles.push({ i: nb[p], c, j: nb[q], linear, theta, cos0: Math.cos(theta * DEG), k: linear ? LINEAR_K : ANGLE_K / sin2, bonds });
          excluded.set(pairKey(nb[p], nb[q]), bonds);
        }
      }
      if (h === 'sp2' && nb.length === 3) this.planars.push({ c, nb, bonds: nb.map(x => bondOf(c, x)) });
    }

    this.twists = findTwistGroups(symbols, info, neighbors, (i, j) => this.bonds[bondOf(i, j)].order);
    for (const g of this.twists) {
      g.pathBonds = g.path.slice(1).map((p, k) => bondOf(g.path[k], p));
      g.quadBonds = g.quads.map(([i, j, k, l]) => [...g.pathBonds, bondOf(i, j), bondOf(k, l)]);
    }

    this.pairs = [];
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        if (bondAt.has(`${i}|${j}`)) continue;
        const range = CONTACT * (VDW_RADIUS[symbols[i]] + VDW_RADIUS[symbols[j]]);
        this.pairs.push({ i, j, range, bonds: excluded.get(pairKey(i, j)) ?? null });
      }
    }

    this.masses = null; // set by the simulation; needed for the tether
    this.molecules = analysis.molecules.map(m => ({ atoms: m.atomIds.map(id => index.get(id)), bonds: m.bonds.map(b => bondOf(index.get(b.a), index.get(b.b))), anchor: null }));
  }

  /** Remembers where each molecule's centre of mass is; the tether pulls it back there. */
  setAnchors(x) {
    for (const m of this.molecules) m.anchor = this.#centre(m, x);
  }

  #centre({ atoms }, x) {
    const c = [0, 0, 0];
    let total = 0;
    for (const i of atoms) {
      const w = this.masses?.[i] ?? 1;
      total += w;
      for (let k = 0; k < 3; k++) c[k] += w * x[i][k];
    }
    return c.map(v => v / total);
  }

  /** Dihedral φ (radians, −π..π) of atoms i-j-k-l. */
  static dihedral(x, [i, j, k, l]) {
    const b1 = sub(x[j], x[i]), b2 = sub(x[k], x[j]), b3 = sub(x[l], x[k]);
    const m = cross(b1, b2), n = cross(b2, b3);
    return Math.atan2(length(b2) * dot(b1, n), dot(m, n));
  }

  /**
   * Potential energy (kJ/mol) at positions x ([x,y,z][]); writes forces into f (same shape).
   */
  evaluate(x, f) {
    let energy = 0;
    for (const v of f) v[0] = v[1] = v[2] = 0;
    const push = (i, v, s) => { f[i][0] += v[0] * s; f[i][1] += v[1] * s; f[i][2] += v[2] * s; };

    for (const b of this.bonds) {
      const d = sub(x[b.j], x[b.i]);
      const r = Math.max(length(d), 1e-6);
      b.r = r;
      b.unit = [d[0] / r, d[1] / r, d[2] / r];
      [b.s, b.ds] = bondSwitch(r - b.r0);
      const e = Math.exp(-b.width * (r - b.r0));
      energy += b.depth * (1 - e) ** 2;
      const dE = 2 * b.depth * b.width * (1 - e) * e;
      push(b.i, b.unit, dE);
      push(b.j, b.unit, -dE);
    }

    /** Product of the switches of `bonds`. */
    const product = bonds => bonds.reduce((p, k) => p * this.bonds[k].s, 1);
    /** Force from the switch of a term worth `e` (before switching). */
    const switchForce = (bonds, e) => {
      for (const k of bonds) {
        const b = this.bonds[k];
        if (b.ds === 0) continue;
        const rest = bonds.reduce((p, o) => (o === k ? p : p * this.bonds[o].s), 1);
        const dE = e * rest * b.ds;
        push(b.i, b.unit, dE);
        push(b.j, b.unit, -dE);
      }
    };

    for (const t of this.angles) {
      const w = product(t.bonds);
      const a = sub(x[t.i], x[t.c]), c = sub(x[t.j], x[t.c]);
      const la = Math.max(length(a), 1e-6), lc = Math.max(length(c), 1e-6);
      const cos = dot(a, c) / (la * lc);
      const e = t.linear ? t.k * (1 + cos) : 0.5 * t.k * (cos - t.cos0) ** 2;
      const dE = t.linear ? t.k : t.k * (cos - t.cos0);
      energy += w * e;
      if (w > 0) {
        for (let k = 0; k < 3; k++) {
          const gi = (c[k] / lc - (cos * a[k]) / la) / la;
          const gj = (a[k] / la - (cos * c[k]) / lc) / lc;
          f[t.i][k] -= w * dE * gi;
          f[t.j][k] -= w * dE * gj;
          f[t.c][k] += w * dE * (gi + gj);
        }
      }
      switchForce(t.bonds, e);
    }

    for (const { c, nb, bonds } of this.planars) {
      const w = product(bonds);
      if (w === 0) continue;
      const v = nb.map(i => sub(x[i], x[c]));
      const l = v.map(p => Math.max(length(p), 1e-6));
      const u = v.map((p, k) => [p[0] / l[k], p[1] / l[k], p[2] / l[k]]);
      const t = dot(u[0], cross(u[1], u[2]));
      const e = 0.5 * PLANAR_K * t * t;
      energy += w * e;
      for (let k = 0; k < 3; k++) {
        const g = cross(u[(k + 1) % 3], u[(k + 2) % 3]); // ∂t/∂u_k
        const along = dot(g, u[k]);
        const grad = g.map((q, m) => (q - along * u[k][m]) / l[k]);
        push(nb[k], grad, -w * PLANAR_K * t);
        push(c, grad, w * PLANAR_K * t);
      }
      switchForce(bonds, e);
    }

    for (const g of this.twists) {
      if (g.barrier === 0) continue;
      const V = g.barrier / g.quads.length;
      g.quads.forEach((quad, q) => {
        const bonds = g.quadBonds[q];
        const w = product(bonds);
        if (w === 0) return;
        const [i, j, k, l] = quad;
        const b1 = sub(x[j], x[i]), b2 = sub(x[k], x[j]), b3 = sub(x[l], x[k]);
        const m = cross(b1, b2), n = cross(b2, b3);
        const L2 = length(b2);
        // Floors keep the force finite if an end momentarily becomes straight.
        const mm = Math.max(dot(m, m), 0.02 * L2 * L2), nn = Math.max(dot(n, n), 0.02 * L2 * L2);
        const phi = Math.atan2(L2 * dot(b1, n), dot(m, n));
        const e = (V / 2) * (1 + g.sign * Math.cos(g.fold * phi));
        const dE = (-V / 2) * g.sign * g.fold * Math.sin(g.fold * phi);
        energy += w * e;
        const gi = m.map(v => (-L2 / mm) * v);
        const gl = n.map(v => (L2 / nn) * v);
        const p = dot(b1, b2) / (L2 * L2), s = dot(b3, b2) / (L2 * L2);
        for (let a = 0; a < 3; a++) {
          const gj = -gi[a] - p * gi[a] + s * gl[a];
          const gk = -gl[a] + p * gi[a] - s * gl[a];
          f[i][a] -= w * dE * gi[a];
          f[j][a] -= w * dE * gj;
          f[k][a] -= w * dE * gk;
          f[l][a] -= w * dE * gl[a];
        }
        switchForce(bonds, e);
      });
    }

    for (const p of this.pairs) {
      const w = p.bonds ? 1 - product(p.bonds) : 1;
      if (w === 0) continue;
      const d = sub(x[p.j], x[p.i]);
      const r = Math.max(length(d), 1e-6);
      if (r >= p.range) continue;
      const t = 1 - r / p.range;
      const e = REPULSION * t * t;
      energy += w * e;
      const dE = (-2 * REPULSION * t) / p.range;
      push(p.i, d, (w * dE) / r);
      push(p.j, d, (-w * dE) / r);
      if (p.bonds) switchForce(p.bonds, -e);
    }

    for (let i = 0; i < this.count; i++) {
      for (let k = 0; k < 3; k++) {
        const over = Math.abs(x[i][k]) - (this.halfExtents[k] - this.margin[i]);
        if (over <= 0) continue;
        energy += 0.5 * WALL_K * over * over;
        f[i][k] -= WALL_K * over * Math.sign(x[i][k]);
      }
    }

    for (const m of this.molecules) {
      if (!m.anchor) continue;
      const c = this.#centre(m, x);
      const d = sub(c, m.anchor);
      energy += 0.5 * TETHER_K * dot(d, d);
      const total = m.atoms.reduce((s, i) => s + (this.masses?.[i] ?? 1), 0);
      for (const i of m.atoms) push(i, d, (-TETHER_K * (this.masses?.[i] ?? 1)) / total);
    }
    return energy;
  }
}

const pairKey = (i, j) => (i < j ? `${i}|${j}` : `${j}|${i}`);
