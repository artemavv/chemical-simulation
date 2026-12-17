/**
 * Keeps the orbitals of a molecule pointing the right way while its atoms move. DOM-free.
 *
 * bondedOrbitals() gives the directions at the target geometry. From then on, for every set of
 * positions:
 *  - orbitals of intact σ bonds point at the neighbour;
 *  - lone pairs and unpaired electrons take the remaining hybrid directions (sp³: opposite to the
 *    bonds; sp²: in the plane of the bonds; sp: opposite to the bond);
 *  - the p orbital of an sp² atom stays perpendicular to the plane of its bonds. Twisting a double
 *    bond therefore turns the p orbitals of its two ends apart and their overlap fades;
 *  - atoms that only have an axis (terminal and sp atoms) align their p orbitals with the π partner;
 *  - whatever the neighbours do not determine is carried along continuously from the last update.
 */
import { add, sub, scale, dot, cross, length, normalize, perpendicularPart, anyPerpendicular } from './vec.js';

const TETRA_HALF = Math.acos(-1 / 3) / 2;

export class LiveOrbitals {
  #atoms = new Map(); // id → { orbitals, dirs }

  /** @param {Map<number, object[]>} orbitalsByAtom from bondedOrbitals(), at the target geometry */
  constructor(orbitalsByAtom) {
    for (const [id, orbitals] of orbitalsByAtom)
      this.#atoms.set(id, { orbitals, dirs: orbitals.map(o => normalize(o.p)) });
  }

  /** Unit direction of the positive lobe of orbital `index` of an atom (null for an s orbital). */
  direction(id, index) { return this.#atoms.get(id).dirs[index]; }
  directions(id) { return this.#atoms.get(id).dirs; }

  /**
   * @param {Map<number, number[]>} positions
   * @param {(a: number, b: number) => boolean} isBroken  whether the bond between two atoms is broken
   */
  update(positions, isBroken = () => false) {
    const planar = [];
    for (const [id, atom] of this.#atoms) {
      const { orbitals, dirs } = atom;
      const live = k => orbitals[k].neighborId != null && !isBroken(id, orbitals[k].neighborId);
      const all = orbitals.map((_, k) => k).filter(k => dirs[k] && orbitals[k].role !== 'core');
      atom.bonds = all.filter(k => orbitals[k].role === 'sigma' && live(k));
      atom.ps = all.filter(k => orbitals[k].kind === 'p' && orbitals[k].role !== 'sigma');
      atom.free = all.filter(k => !atom.bonds.includes(k) && !atom.ps.includes(k));
      atom.hybrids = orbitals.filter(o => o.kind === 'hybrid').length;
      atom.axis = null;
      if (atom.bonds.length === 0) continue; // all bonds broken (or an s orbital): keep directions

      const before = dirs[atom.bonds[0]];
      for (const k of atom.bonds) {
        dirs[k] = normalize(sub(positions.get(orbitals[k].neighborId), positions.get(id))) ?? dirs[k];
      }
      atom.axis = dirs[atom.bonds[0]];
      const turn = minimalRotation(before, atom.axis);
      for (const k of [...atom.ps, ...atom.free]) dirs[k] = turn(dirs[k]);
      if (atom.hybrids === 4) placeSp3(atom);
      else if (atom.hybrids === 3 && atom.bonds.length >= 2) { placeSp2(atom); planar.push(id); }
      else if (atom.hybrids === 2 && atom.bonds.length === 1) for (const k of atom.free) dirs[k] = scale(atom.axis, -1);
    }
    this.#alignPi(planar, isBroken);
    this.#matchSigns();
  }

  /** Spreads p directions from atoms whose plane fixes them to atoms that only have an axis. */
  #alignPi(planar, isBroken) {
    const done = new Set(planar);
    const spread = queue => {
      while (queue.length) {
        const id = queue.shift();
        const { orbitals, dirs, ps } = this.#atoms.get(id);
        for (const k of ps) {
          const { role, neighborId, piIndex } = orbitals[k];
          if (role !== 'pi' || done.has(neighborId) || isBroken(id, neighborId)) continue;
          const other = this.#atoms.get(neighborId);
          const own = other.orbitals.findIndex(o => o.role === 'pi' && o.neighborId === id && o.piIndex === piIndex);
          settleAxisAtom(other, own, dirs[k]);
          done.add(neighborId);
          queue.push(neighborId);
        }
      }
    };
    spread([...planar]);
    for (const [id, atom] of this.#atoms) {
      if (done.has(id) || !atom.axis || atom.ps.length === 0) continue;
      settleAxisAtom(atom, atom.ps[0], atom.dirs[atom.ps[0]]);
      done.add(id);
      spread([id]);
    }
  }

  /** π partners keep the same sign on the same side, so that their lobes overlap constructively. */
  #matchSigns() {
    for (const [id, { orbitals, dirs }] of this.#atoms) {
      orbitals.forEach((o, k) => {
        if (o.role !== 'pi' || id > o.neighborId) return;
        const other = this.#atoms.get(o.neighborId);
        const m = other.orbitals.findIndex(q => q.role === 'pi' && q.neighborId === id && q.piIndex === o.piIndex);
        if (m >= 0 && dot(dirs[k], other.dirs[m]) < 0) other.dirs[m] = scale(other.dirs[m], -1);
      });
    }
  }

  /**
   * How well two π partners line up: |cos| of the angle between them seen along the bond.
   * 1 = parallel (full overlap), 0 = perpendicular (no overlap).
   */
  piAlignment(idA, indexA, idB, indexB, axis) {
    const a = perpendicularPart(this.direction(idA, indexA), axis), b = perpendicularPart(this.direction(idB, indexB), axis);
    return a && b ? Math.abs(dot(a, b)) : 0;
  }
}

/** sp³: the free directions left by 3 or 2 bonds (with fewer, they are just carried along). */
function placeSp3({ dirs, bonds, free }) {
  const u = bonds.map(k => dirs[k]);
  if (bonds.length === 3 && free.length) {
    // Opposite to the pyramid of the bonds; flips with it when ammonia turns inside out.
    const sum = add(add(u[0], u[1]), u[2]);
    const n = normalize(cross(sub(u[1], u[0]), sub(u[2], u[0])));
    if (n) dirs[free[0]] = dot(n, sum) > 0 ? scale(n, -1) : n;
  } else if (bonds.length === 2 && free.length === 2) {
    const back = normalize(scale(add(u[0], u[1]), -1));
    const side = normalize(cross(u[0], u[1]));
    if (!back || !side) return;
    const [p, q] = free;
    const sign = dot(sub(dirs[p], dirs[q]), side) >= 0 ? 1 : -1;
    const at = s => add(scale(back, Math.cos(TETRA_HALF)), scale(side, s * Math.sin(TETRA_HALF)));
    dirs[p] = at(sign);
    dirs[q] = at(-sign);
  }
}

/** sp² with ≥ 2 bonds: p orbital ⟂ the plane of the bonds, free hybrid opposite to them. */
function placeSp2({ dirs, bonds, ps, free }) {
  const u = bonds.map(k => dirs[k]);
  const n = normalize(u.length === 3 ? cross(sub(u[1], u[0]), sub(u[2], u[0])) : cross(u[0], u[1]));
  if (n && ps.length) dirs[ps[0]] = dot(n, dirs[ps[0]]) < 0 ? scale(n, -1) : n;
  if (free.length && u.length === 2) dirs[free[0]] = normalize(scale(add(u[0], u[1]), -1)) ?? dirs[free[0]];
}

/** Terminal or sp atom: p orbital `first` along `wanted` (made ⟂ the axis), the other one ⟂ both. */
function settleAxisAtom({ dirs, axis, ps, free, hybrids }, first, wanted) {
  if (!axis) return;
  const follow = (dir, old) => (dot(dir, old) < 0 ? scale(dir, -1) : dir);
  const p = perpendicularPart(wanted, axis) ?? perpendicularPart(dirs[first], axis) ?? anyPerpendicular(axis);
  dirs[first] = follow(p, dirs[first]);
  const side = cross(axis, p);
  for (const k of ps) if (k !== first) dirs[k] = follow(side, dirs[k]);
  if (hybrids === 3 && free.length === 2) {
    // sp² with a single bond: the two free hybrids lie in the plane ⟂ to the p orbital.
    const at = s => add(scale(axis, -0.5), scale(side, (s * Math.sqrt(3)) / 2));
    const sign = dot(sub(dirs[free[0]], dirs[free[1]]), side) >= 0 ? 1 : -1;
    dirs[free[0]] = at(sign);
    dirs[free[1]] = at(-sign);
  }
}

/** Smallest rotation taking unit vector a to unit vector b, as a function on vectors. */
function minimalRotation(a, b) {
  const c = dot(a, b);
  if (c < -0.9999) return v => v; // opposite: no unique rotation; the next rules settle directions
  const k = cross(a, b);
  return v => {
    const r = add(add(scale(v, c), cross(k, v)), scale(k, dot(k, v) / (1 + c)));
    return length(r) > 1e-9 ? normalize(r) : v;
  };
}
