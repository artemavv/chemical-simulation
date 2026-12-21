import { Emitter } from './events.js';
import { getMolecule } from '../data/molecules.js';
import { randomRotation, toWorld } from '../sim/rigidBodies.js';

/** Closest distance between two molecules' centres when the student places them, Å. */
export const MIN_DISTANCE = 2.7;
const SPACING = 2.9;
const MARGIN = 1.2; // Å between a molecule's centre and the chamber wall

/**
 * Molecules in the chamber of the hydrogen-bond demo. DOM- and Three-free. Each molecule is a rigid
 * body (see sim/rigidBodies.js) that the simulation moves in place.
 *
 * Events: 'added' (molecule), 'removed' (molecule), 'moved' — positions or orientations changed
 *         (by the student or by the simulation), 'selection-changed' (id | null),
 *         'changed' — molecules were added or removed
 */
export class MoleculeModel extends Emitter {
  #molecules = new Map();
  #nextId = 1;
  #selectedId = null;

  constructor({ halfExtents, maxMolecules, random = Math.random }) {
    super();
    Object.assign(this, { halfExtents, maxMolecules, random });
  }

  get molecules() { return [...this.#molecules.values()]; }
  get count() { return this.#molecules.size; }
  get selectedId() { return this.#selectedId; }
  get selected() { return this.get(this.#selectedId); }
  get(id) { return this.#molecules.get(id) ?? null; }
  isFull() { return this.count >= this.maxMolecules; }

  /** Adds a molecule with a random orientation; returns it, or null if there is no room. */
  add(species, position) {
    getMolecule(species); // throws for unknown ones
    if (this.isFull()) return null;
    const free = this.#resolve(null, position);
    if (!free) return null;
    const molecule = {
      id: this.#nextId++, species, position: free, rotation: randomRotation(this.random),
      velocity: [0, 0, 0], spin: [0, 0, 0],
    };
    this.#molecules.set(molecule.id, molecule);
    this.emit('added', molecule);
    this.emit('changed');
    return molecule;
  }

  /** Moves a molecule horizontally, as near to `position` as the others allow (its height is kept). */
  move(id, position) {
    const m = this.get(id);
    const free = m && this.#resolve(id, [position[0], m.position[1], position[2]]);
    if (!free) return;
    m.position = free;
    m.velocity = [0, 0, 0];
    this.emit('moved');
  }

  /** Turns a molecule by `angle` (radians) about a unit axis through its centre (world frame). */
  turn(id, [x, y, z], angle) {
    const m = this.get(id);
    if (!m) return;
    const c = Math.cos(angle), s = Math.sin(angle), t = 1 - c;
    const Q = [
      t * x * x + c, t * x * y - s * z, t * x * z + s * y,
      t * x * y + s * z, t * y * y + c, t * y * z - s * x,
      t * x * z - s * y, t * y * z + s * x, t * z * z + c,
    ];
    const R = m.rotation;
    m.rotation = Array.from({ length: 9 }, (_, k) => {
      const row = 3 * Math.floor(k / 3), col = k % 3;
      return Q[row] * R[col] + Q[row + 1] * R[3 + col] + Q[row + 2] * R[6 + col];
    });
    m.spin = [0, 0, 0];
    this.emit('moved');
  }

  remove(id) {
    const m = this.get(id);
    if (!m) return;
    if (this.#selectedId === id) this.select(null);
    this.#molecules.delete(id);
    this.emit('removed', m);
    this.emit('changed');
  }

  clear() {
    for (const { id } of this.molecules) this.remove(id);
  }

  select(id) {
    const next = this.#molecules.has(id) ? id : null;
    if (next === this.#selectedId) return;
    this.#selectedId = next;
    this.emit('selection-changed', next);
  }

  /**
   * Free position in the y = 0 plane nearest the chamber centre, or null. Staggered rows come first
   * (they hold the most molecules); between hand-placed molecules any gap will do.
   */
  findFreeSpot() {
    const [hx, , hz] = this.halfExtents.map(v => v - MARGIN);
    const rows = [], gaps = [];
    const rowStep = SPACING * Math.sin(Math.PI / 3);
    for (let r = -3; r <= 3; r++)
      for (let c = -4; c <= 4; c++) rows.push([(c + (r % 2 ? 0.5 : 0)) * SPACING, 0, (r + 0.5) * rowStep]);
    for (let x = -hx; x <= hx; x += 0.4)
      for (let z = -hz; z <= hz; z += 0.4) gaps.push([x, 0, z]);
    for (const spots of [rows, gaps]) {
      const inside = spots.filter(p => Math.abs(p[0]) <= hx + 0.01 && Math.abs(p[2]) <= hz + 0.01);
      inside.sort((p, q) => Math.hypot(...p) - Math.hypot(...q));
      const spot = inside.find(p => this.#isFree(null, p));
      if (spot) return spot;
    }
    return null;
  }

  #isFree(id, p) {
    return this.molecules.every(o => o.id === id || Math.hypot(...p.map((v, k) => v - o.position[k])) >= MIN_DISTANCE - 1e-6);
  }

  /** Clamps into the chamber and pushes horizontally out of other molecules; null if that fails. */
  #resolve(id, position) {
    const clamp = p => p.map((v, k) => Math.max(MARGIN - this.halfExtents[k], Math.min(this.halfExtents[k] - MARGIN, v)));
    let p = clamp(position);
    for (let iteration = 0; iteration < 20 && !this.#isFree(id, p); iteration++) {
      for (const o of this.molecules) {
        if (o.id === id) continue;
        const [dx, dy, dz] = p.map((v, k) => v - o.position[k]);
        if (Math.hypot(dx, dy, dz) >= MIN_DISTANCE - 1e-6) continue;
        const wanted = Math.sqrt(Math.max(MIN_DISTANCE ** 2 - dy * dy, 0));
        const now = Math.hypot(dx, dz);
        const [ux, uz] = now > 1e-6 ? [dx / now, dz / now] : [1, 0];
        p = [o.position[0] + ux * wanted, p[1], o.position[2] + uz * wanted];
      }
      p = clamp(p);
    }
    return this.#isFree(id, p) ? p : null;
  }
}

/** World positions of a molecule's atoms: [heavy atom, H, H, …]. */
export function atomPositions(molecule) {
  return getMolecule(molecule.species).atoms.map(a => toWorld(molecule, a.position));
}
