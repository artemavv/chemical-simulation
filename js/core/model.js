import { Emitter } from './events.js';
import { radiusAngstrom } from '../data/elements.js';

/**
 * State of the simulation chamber. Free of DOM and Three.js so it can be unit-tested
 * and later driven by the physics engine. Positions are [x, y, z] arrays in Å.
 *
 * Events: 'atom-added' (atom), 'atom-moved' (atom), 'atom-removed' (atom),
 *         'cleared', 'selection-changed' (id | null),
 *         'changed' — the student edited the chamber (add/move/remove/clear),
 *         'simulated' — the simulation moved atoms (setPositions); not an edit
 */
export class ChamberModel extends Emitter {
  #atoms = new Map();
  #nextId = 1;
  #selectedId = null;

  /**
   * @param {object} opts
   * @param {[number, number, number]} opts.halfExtents  chamber half-size in Å
   * @param {number} opts.maxAtoms
   */
  constructor({ halfExtents = [7, 5, 5], maxAtoms = 12 } = {}) {
    super();
    this.halfExtents = halfExtents;
    this.maxAtoms = maxAtoms;
  }

  get atoms() { return [...this.#atoms.values()]; }
  get count() { return this.#atoms.size; }
  get selectedId() { return this.#selectedId; }
  get selected() { return this.#atoms.get(this.#selectedId) ?? null; }
  getAtom(id) { return this.#atoms.get(id) ?? null; }
  isFull() { return this.#atoms.size >= this.maxAtoms; }

  /**
   * Adds an atom; returns it, or null if the chamber is full.
   * With { lockY: true } overlaps are resolved by moving only in the XZ plane (y is kept).
   */
  addAtom(symbol, position, { lockY = false } = {}) {
    if (this.isFull()) return null;
    const atom = { id: this.#nextId++, symbol, position: [0, 0, 0] };
    atom.position = this.#resolve(atom, position, lockY);
    this.#atoms.set(atom.id, atom);
    this.emit('atom-added', atom);
    this.emit('changed');
    return atom;
  }

  /** Moves an atom, keeping it inside the chamber and apart from other atoms (see addAtom for lockY). */
  moveAtom(id, position, { lockY = false } = {}) {
    const atom = this.#atoms.get(id);
    if (!atom) return;
    atom.position = this.#resolve(atom, position, lockY);
    this.emit('atom-moved', atom);
    this.emit('changed');
  }

  /**
   * Moves atoms as the simulation dictates (no clamping or overlap resolution: bonded atoms are
   * closer than the sum of their covalent radii). Emits 'atom-moved' per atom and 'simulated',
   * but not 'changed', so results that depend on the student's edits stay valid.
   * @param {Map<number, number[]>} positions
   */
  setPositions(positions) {
    for (const [id, p] of positions) {
      const atom = this.#atoms.get(id);
      if (!atom) continue;
      atom.position = [p[0], p[1], p[2]];
      this.emit('atom-moved', atom);
    }
    this.emit('simulated');
  }

  removeAtom(id) {
    const atom = this.#atoms.get(id);
    if (!atom) return;
    if (this.#selectedId === id) this.select(null);
    this.#atoms.delete(id);
    this.emit('atom-removed', atom);
    this.emit('changed');
  }

  clear() {
    this.select(null);
    this.#atoms.clear();
    this.emit('cleared');
    this.emit('changed');
  }

  select(id) {
    const next = id != null && this.#atoms.has(id) ? id : null;
    if (next === this.#selectedId) return;
    this.#selectedId = next;
    this.emit('selection-changed', next);
  }

  /** Free position in the horizontal plane at height y, nearest the chamber center (click-to-add). */
  findFreeSpot(symbol, y = 0) {
    const r = radiusAngstrom(symbol);
    const step = 1.6;
    const candidates = [];
    for (let x = -4; x <= 4; x++)
      for (let z = -3; z <= 3; z++)
        candidates.push([x * step, y, z * step]);
    candidates.sort((a, b) => norm(a) - norm(b));
    const probe = { id: -1, symbol };
    for (const c of candidates) {
      const clamped = this.#clamp(c, r);
      if (this.#isFree(probe, clamped)) return clamped;
    }
    return [0, y, 0];
  }

  /** Minimum allowed center distance between two atoms: sum of covalent radii. */
  static minDistance(symbolA, symbolB) {
    return radiusAngstrom(symbolA) + radiusAngstrom(symbolB);
  }

  #clamp(p, margin) {
    return p.map((v, i) => Math.max(-this.halfExtents[i] + margin, Math.min(this.halfExtents[i] - margin, v)));
  }

  #isFree(atom, p) {
    for (const other of this.#atoms.values()) {
      if (other.id === atom.id) continue;
      if (dist(p, other.position) < ChamberModel.minDistance(atom.symbol, other.symbol) - 1e-6) return false;
    }
    return true;
  }

  /**
   * Clamp into the chamber and push out of overlaps with other atoms.
   * lockY: push only horizontally, to the XZ distance that gives the minimum 3D separation.
   */
  #resolve(atom, position, lockY = false) {
    const margin = radiusAngstrom(atom.symbol);
    let p = this.#clamp(position.slice(), margin);
    for (let iter = 0; iter < 12; iter++) {
      let moved = false;
      for (const other of this.#atoms.values()) {
        if (other.id === atom.id) continue;
        const min = ChamberModel.minDistance(atom.symbol, other.symbol);
        const d = dist(p, other.position);
        if (d >= min - 1e-6) continue;
        const delta = sub(p, other.position);
        if (lockY) {
          const dy = delta[1];
          const h = Math.sqrt(Math.max(min * min - dy * dy, 0));
          const dxz = Math.hypot(delta[0], delta[2]);
          const [ux, uz] = dxz > 1e-6 ? [delta[0] / dxz, delta[2] / dxz] : [1, 0];
          p = [other.position[0] + ux * h, p[1], other.position[2] + uz * h];
        } else {
          const dir = d > 1e-6 ? delta.map(v => v / d) : [1, 0, 0];
          p = other.position.map((v, i) => v + dir[i] * min);
        }
        moved = true;
      }
      p = this.#clamp(p, margin);
      if (!moved) break;
    }
    return p;
  }
}

const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const norm = a => Math.hypot(a[0], a[1], a[2]);
const dist = (a, b) => norm(sub(a, b));
