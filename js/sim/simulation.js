/**
 * Molecular dynamics of the bonded molecules: force field + Langevin thermostat (BAOAB splitting
 * of velocity Verlet). DOM-free; the student sees it in slow motion, femtoseconds per second.
 *
 * Public times are in fs, temperatures in K, positions in Å, angles in radians.
 */
import { ForceField, BREAK_STRETCH, REFORM_STRETCH, twistEnergy } from './forcefield.js';
import { getElement } from '../data/elements.js';
import { sub, add, scale, dot, cross, normalize } from '../chem/vec.js';

const FS = 0.01;              // 1 fs in internal time units (100 fs, from Å, amu and kJ/mol)
const MAX_STEP = 0.5;         // fs; the fastest vibration (H₂) has a period of about 8 fs
const FRICTION = 0.5;         // per 100 fs
export const GAS_CONSTANT = 0.0083145; // kJ/(mol·K)

export class Simulation {
  temperature = 0;
  /** When false, the overall rotation of unbroken molecules is removed, so vibrations are easy to see. */
  tumble = false;
  time = 0;

  /**
   * @param {{id, symbol, position}[]} atoms  starting positions
   * @param analysis     result of analyze()
   * @param halfExtents  chamber half-size
   * @param {() => number} random  uniform random numbers in [0, 1)
   */
  constructor(atoms, analysis, halfExtents, random = Math.random) {
    this.ids = atoms.map(a => a.id);
    this.x = atoms.map(a => [...a.position]);
    this.v = atoms.map(() => [0, 0, 0]);
    this.f = atoms.map(() => [0, 0, 0]);
    this.masses = atoms.map(a => getElement(a.symbol).mass);
    this.field = new ForceField(atoms, analysis, halfExtents);
    this.field.masses = this.masses;
    this.field.setAnchors(this.x);
    this.broken = this.field.bonds.map(() => false);
    this.random = random;
    this.energy = this.field.evaluate(this.x, this.f);
    // Twists are measured from the starting (most stable) arrangement.
    for (const g of this.field.twists) g.reference = g.quads.map(q => ForceField.dihedral(this.x, q));
  }

  positions() {
    return new Map(this.ids.map((id, i) => [id, this.x[i]]));
  }

  /** Advances by `fs`; returns the bonds that broke or re-formed: [{ bond, broken }]. */
  advance(fs) {
    const steps = Math.max(1, Math.ceil(fs / MAX_STEP));
    const changes = [];
    for (let k = 0; k < steps; k++) {
      this.#step((fs / steps) * FS);
      changes.push(...this.#updateBonds());
    }
    this.time += fs;
    return changes;
  }

  #step(dt) {
    const { x, v, f, masses } = this;
    const kick = () => v.forEach((vi, i) => { for (let k = 0; k < 3; k++) vi[k] += (0.5 * dt * f[i][k]) / masses[i]; });
    const drift = () => x.forEach((xi, i) => { for (let k = 0; k < 3; k++) xi[k] += 0.5 * dt * v[i][k]; });
    kick();
    drift();
    const keep = Math.exp(-FRICTION * dt);
    const noise = Math.sqrt((1 - keep * keep) * GAS_CONSTANT * this.temperature);
    v.forEach((vi, i) => {
      const s = noise / Math.sqrt(masses[i]);
      for (let k = 0; k < 3; k++) vi[k] = keep * vi[k] + (s ? s * this.#gauss() : 0);
    });
    if (!this.tumble) this.#stopRotation();
    drift();
    this.energy = this.field.evaluate(x, f);
    kick();
  }

  #gauss() {
    return Math.sqrt(-2 * Math.log(1 - this.random())) * Math.cos(2 * Math.PI * this.random());
  }

  #updateBonds() {
    const changes = [];
    this.field.bonds.forEach((b, k) => {
      const stretch = b.r - b.r0;
      const now = this.broken[k] ? stretch > REFORM_STRETCH : stretch > BREAK_STRETCH;
      if (now === this.broken[k]) return;
      this.broken[k] = now;
      changes.push({ bond: k, broken: now });
    });
    return changes;
  }

  /** Removes the angular momentum of every molecule whose bonds are all intact. */
  #stopRotation() {
    const { x, v, masses } = this;
    for (const m of this.field.molecules) {
      if (m.atoms.length < 2 || m.bonds.some(k => this.broken[k])) continue;
      let total = 0, c = [0, 0, 0], vc = [0, 0, 0];
      for (const i of m.atoms) {
        total += masses[i];
        c = add(c, scale(x[i], masses[i]));
        vc = add(vc, scale(v[i], masses[i]));
      }
      c = scale(c, 1 / total);
      vc = scale(vc, 1 / total);
      let L = [0, 0, 0];
      const I = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
      let trace = 0;
      for (const i of m.atoms) {
        const r = sub(x[i], c);
        L = add(L, scale(cross(r, sub(v[i], vc)), masses[i]));
        const r2 = dot(r, r);
        for (let p = 0; p < 3; p++) for (let q = 0; q < 3; q++) I[p][q] += masses[i] * ((p === q ? r2 : 0) - r[p] * r[q]);
        trace += masses[i] * r2;
      }
      // A linear molecule has no inertia about its axis: a tiny regularization keeps I invertible.
      for (let p = 0; p < 3; p++) I[p][p] += 1e-6 * trace + 1e-12;
      const w = solve3(I, L);
      for (const i of m.atoms) v[i] = sub(v[i], cross(w, sub(x[i], c)));
    }
  }

  /** Sets random velocities of a small temperature (K). */
  nudge(kelvin) {
    this.v.forEach((vi, i) => {
      const s = Math.sqrt((GAS_CONSTANT * kelvin) / this.masses[i]);
      for (let k = 0; k < 3; k++) vi[k] = s * this.#gauss();
    });
  }

  /** True at 0 K once everything has stopped, so there is nothing left to compute. */
  atRest() {
    return this.temperature === 0 && this.kineticTemperature() < 0.002 &&
      this.f.every(f => Math.hypot(f[0], f[1], f[2]) < 0.5);
  }

  /** Temperature corresponding to the current kinetic energy (fluctuates strongly: few atoms). */
  kineticTemperature() {
    const twice = this.v.reduce((s, vi, i) => s + this.masses[i] * dot(vi, vi), 0);
    return twice / (3 * this.x.length * GAS_CONSTANT);
  }

  /** Bond angles at every atom with ≥ 2 intact bonds: [{ i, c, j, theta, value }] in degrees. */
  angles() {
    return this.field.angles.filter(t => t.bonds.every(k => !this.broken[k])).map(t => {
      const a = normalize(sub(this.x[t.i], this.x[t.c])), b = normalize(sub(this.x[t.j], this.x[t.c]));
      return { ...t, value: (Math.acos(Math.max(-1, Math.min(1, dot(a, b)))) * 180) / Math.PI };
    });
  }

  /* ------------------------------------------------------------------ twist */

  get twists() { return this.field.twists; }

  /** True while the bonds along the twist axis hold. */
  canTwist(group) { return group.pathBonds.every(k => !this.broken[k]); }

  /** Current twist of a group away from its starting arrangement, radians in (−π, π]. */
  twistOf(group) {
    let s = 0, c = 0;
    group.quads.forEach((q, k) => {
      const d = ForceField.dihedral(this.x, q) - group.reference[k];
      s += Math.sin(d);
      c += Math.cos(d);
    });
    return Math.atan2(s, c);
  }

  /** Energy cost of the current twist, kJ/mol. */
  twistEnergy(group) { return twistEnergy(group, this.twistOf(group)); }

  /**
   * Turns the lighter half of the molecule rigidly about the group's axis until the twist is
   * `target`, and stops all motion (the student is holding it).
   */
  setTwist(group, target) {
    const { x, v } = this;
    const { path, pathBonds } = group;
    const far = this.#side(path.at(-1), pathBonds);
    const near = this.#side(path[0], pathBonds);
    const weight = side => side.reduce((s, i) => s + this.masses[i], 0);
    const turnFar = weight(far) <= weight(near);
    const origin = x[path[0]];
    const axis = normalize(sub(x[path.at(-1)], x[path[0]]));
    const angle = (target - this.twistOf(group)) * (turnFar ? 1 : -1);
    const cos = Math.cos(angle), sin = Math.sin(angle);
    for (const i of turnFar ? far : near) {
      const r = sub(x[i], origin);
      // Rodrigues' rotation formula
      x[i] = add(origin, add(add(scale(r, cos), scale(cross(axis, r), sin)), scale(axis, dot(axis, r) * (1 - cos))));
    }
    for (const vi of v) vi.fill(0);
    this.energy = this.field.evaluate(x, this.f);
  }

  /** Atoms connected to `from` without going through the twist axis. */
  #side(from, pathBonds) {
    const seen = new Set([from]);
    const queue = [from];
    while (queue.length) {
      const i = queue.pop();
      this.field.bonds.forEach((b, k) => {
        if (this.broken[k] || pathBonds.includes(k) || (b.i !== i && b.j !== i)) return;
        const j = b.i === i ? b.j : b.i;
        if (!seen.has(j)) { seen.add(j); queue.push(j); }
      });
    }
    return [...seen];
  }
}

/** Solves the symmetric 3×3 system A·w = b (Cramer's rule). */
function solve3(A, b) {
  const det = dot(A[0], cross(A[1], A[2]));
  const column = k => [0, 1, 2].map(r => [0, 1, 2].map(c => (c === k ? b[r] : A[r][c])));
  return [0, 1, 2].map(k => { const M = column(k); return dot(M[0], cross(M[1], M[2])) / det; });
}
