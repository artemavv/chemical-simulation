/**
 * Target 3D geometry of the molecules found by `analyze` (VSEPR, idealized angles), plus the
 * orbital frame of every atom: which direction each σ bond, lone pair and π orbital points.
 * DOM-free. M4 animates atoms toward these positions and builds hybrid orbitals from the frames.
 *
 * Construction: start at a root atom (most neighbours), walk the bond tree; at each atom the ideal
 * domain directions (linear / trigonal / tetrahedral) are oriented so that
 *  - one domain points back to the parent atom,
 *  - across a multiple bond the π orbitals are parallel to the parent's (planar ethene, allene twist),
 *  - across a single bond one substituent is anti to one of the parent's (staggered ethane),
 *  - otherwise the student's placement decides the roll (keeps the layout recognisable).
 * Each molecule keeps the centroid of the student's placement.
 */
import { bondLength } from './bondData.js';
import { add, sub, scale, dot, cross, normalize, perpendicularPart, anyPerpendicular } from './vec.js';

export const IDEAL_ANGLE = { sp: 180, sp2: 120, sp3: Math.acos(-1 / 3) * (180 / Math.PI) };

const TETRA_COS = -1 / 3;
const TETRA_SIN = Math.sqrt(8 / 9);
const SQRT3_2 = Math.sqrt(3) / 2;

/**
 * σ-domain directions and π orbital directions for a hybridization, in the frame (u, v, w)
 * where u points to the first (parent) neighbour.
 */
function domainSet(hybridization, u, v, w) {
  switch (hybridization) {
    case 's': return { sigma: [u], pi: [] };
    case 'p': return { sigma: [u], pi: [v, w] };
    case 'sp': return { sigma: [u, scale(u, -1)], pi: [v, w] };
    case 'sp2': return {
      sigma: [u, add(scale(u, -0.5), scale(v, SQRT3_2)), add(scale(u, -0.5), scale(v, -SQRT3_2))],
      pi: [w],
    };
    case 'sp3': return {
      sigma: [u, ...[0, 1, 2].map(k => {
        const phi = (2 * Math.PI * k) / 3;
        return add(scale(u, TETRA_COS), add(scale(v, TETRA_SIN * Math.cos(phi)), scale(w, TETRA_SIN * Math.sin(phi))));
      })],
      pi: [],
    };
    default: return { sigma: [], pi: [] };
  }
}

/**
 * @param analysis result of analyze()
 * @param atoms    [{ id, symbol, position }] — the student's placement
 * @returns {{ positions: Map<id, number[]>, frames: Map<id, Frame> }}
 *   Frame: { hybridization, axes: {u, v, w}, domains: [{ kind: 'bond'|'lone'|'radical', dir|null, neighborId? }],
 *            pi: [{ dir, neighborId }] }  (dir null = spherical s lone pair of a terminal atom)
 */
export function buildGeometry(analysis, atoms) {
  const start = new Map(atoms.map(a => [a.id, a.position]));
  const symbol = new Map(atoms.map(a => [a.id, a.symbol]));
  const bondOrder = new Map();
  for (const b of analysis.bonds) {
    bondOrder.set(`${b.a}|${b.b}`, b.order);
    bondOrder.set(`${b.b}|${b.a}`, b.order);
  }
  const orderOf = (x, y) => bondOrder.get(`${x}|${y}`) ?? 0;
  const info = id => analysis.atoms.get(id);
  const currentDir = (from, to) => normalize(sub(start.get(to), start.get(from)));

  const positions = new Map();
  const frames = new Map();

  for (const mol of analysis.molecules) {
    if (mol.isolated) {
      const id = mol.atomIds[0];
      positions.set(id, [...start.get(id)]);
      frames.set(id, { hybridization: info(id).hybridization, axes: null, domains: [], pi: [] });
      continue;
    }
    const byPriority = ids => [...ids].sort((p, q) =>
      info(q).neighbors.length - info(p).neighbors.length || info(q).stericNumber - info(p).stericNumber || p - q);
    const root = byPriority(mol.atomIds)[0];
    const firstNeighbor = byPriority(info(root).neighbors)[0];
    const u = currentDir(root, firstNeighbor) ?? [1, 0, 0];
    const second = byPriority(info(root).neighbors)[1];
    positions.set(root, [...start.get(root)]);
    place(root, null, firstNeighbor, u, second != null ? { type: 'hint', vec: currentDir(root, second) } : { type: 'none' });

    // Keep the centroid of the student's placement.
    const c0 = centroid(mol.atomIds.map(id => start.get(id)));
    const c1 = centroid(mol.atomIds.map(id => positions.get(id)));
    const shift = sub(c0, c1);
    for (const id of mol.atomIds) positions.set(id, add(positions.get(id), shift));
  }
  return { positions, frames };

  function place(x, parent, first, u, roll) {
    const A = info(x);
    const v = chooseRoll(A.hybridization, u, roll);
    const w = cross(u, v);
    const set = domainSet(A.hybridization, u, v, w);

    // σ domains: domain 0 → parent (or first neighbour of the root); others matched to the
    // remaining neighbours by how well they fit the student's placement.
    const domains = set.sigma.map(dir => ({ kind: null, dir }));
    domains[0].kind = 'bond';
    domains[0].neighborId = first;
    // Neighbours this call places: all but the parent (for the root that includes `first`).
    const children = A.neighbors.filter(id => id !== parent);
    const options = [];
    children.filter(c => c !== first).forEach(c => {
      const cur = currentDir(x, c) ?? [0, 0, 0];
      for (let d = 1; d < domains.length; d++) options.push({ c, d, fit: dot(cur, domains[d].dir) });
    });
    options.sort((p, q) => q.fit - p.fit);
    const domainOf = new Map();
    for (const { c, d } of options) {
      if (domainOf.has(c) || domains[d].kind) continue;
      domains[d].kind = 'bond';
      domains[d].neighborId = c;
      domainOf.set(c, d);
    }
    if (first !== parent) domainOf.set(first, 0);

    // π orbitals: the parent bond takes the first ones (already aligned by chooseRoll).
    const piFree = set.pi.slice();
    const pi = [];
    const piFor = new Map();
    const takePi = (nbr, k) => {
      const dirs = piFree.splice(0, k);
      dirs.forEach(dir => pi.push({ dir, neighborId: nbr }));
      piFor.set(nbr, dirs);
    };
    if (parent != null) takePi(parent, orderOf(x, parent) - 1);
    for (const c of [...A.neighbors].filter(id => id !== parent).sort((p, q) => p - q)) takePi(c, orderOf(x, c) - 1);

    // Lone pairs and unpaired electrons fill the remaining domains; a terminal atom (pure p σ)
    // keeps one pair in its s orbital and the rest in p orbitals not used for π.
    const nonBonding = [
      ...Array(A.lonePairs).fill('lone'),
      ...Array(A.unpaired).fill('radical'),
    ];
    if (A.hybridization === 'p') {
      const slots = [null, ...piFree];
      nonBonding.forEach((kind, k) => domains.push({ kind, dir: slots[k] ?? null }));
    } else {
      for (const d of domains) if (!d.kind) d.kind = nonBonding.shift() ?? 'empty';
    }
    frames.set(x, { hybridization: A.hybridization, axes: { u, v, w }, domains, pi });

    // Place and recurse into children.
    for (const c of children) {
      if (positions.has(c)) continue;
      const dir = domains[domainOf.get(c)].dir;
      positions.set(c, add(positions.get(x), scale(dir, bondLength(symbol.get(x), symbol.get(c), orderOf(x, c)))));
      const uc = scale(dir, -1);
      let childRoll;
      if (orderOf(x, c) > 1) {
        childRoll = { type: 'pi', vec: piFor.get(c)[0] };
      } else {
        // Anti to another domain of x (staggered); any domain with a perpendicular component works.
        const other = domains.find((d, k) => k !== domainOf.get(c) && d.dir && perpendicularPart(d.dir, uc));
        const grand = info(c).neighbors.find(id => id !== x);
        childRoll = other ? { type: 'stagger', vec: other.dir }
          : grand != null ? { type: 'hint', vec: currentDir(c, grand) } : { type: 'none' };
      }
      place(c, x, x, uc, childRoll);
    }
  }
}

/** Second frame axis v (⟂ u) from the roll constraint. */
function chooseRoll(hybridization, u, roll) {
  let v = null;
  if (roll.type === 'pi' && roll.vec) {
    const t = perpendicularPart(roll.vec, u);
    // sp²: its single π orbital is w = u × v, so v = t × u puts w along t. sp / p: π orbitals are v, w.
    if (t) v = hybridization === 'sp2' ? normalize(cross(t, u)) : t;
  } else if (roll.type === 'stagger' && roll.vec) {
    const e = perpendicularPart(roll.vec, u);
    if (e) v = scale(e, -1);
  } else if (roll.type === 'hint' && roll.vec) {
    v = perpendicularPart(roll.vec, u);
  }
  return v ?? anyPerpendicular(u);
}

function centroid(points) {
  const s = points.reduce((acc, p) => add(acc, p), [0, 0, 0]);
  return scale(s, 1 / points.length);
}

/**
 * Shifts each molecule (as a whole) so all its atoms lie inside the chamber, keeping `margin(id)`
 * from the walls. Mutates and returns `positions`. A molecule larger than the chamber is centred.
 */
export function fitInside(positions, molecules, halfExtents, margin = () => 0) {
  for (const mol of molecules) {
    if (mol.isolated) continue;
    const shift = [0, 0, 0];
    for (let k = 0; k < 3; k++) {
      let lo = Infinity, hi = -Infinity;
      for (const id of mol.atomIds) {
        lo = Math.min(lo, positions.get(id)[k] - margin(id));
        hi = Math.max(hi, positions.get(id)[k] + margin(id));
      }
      const h = halfExtents[k];
      if (hi - lo > 2 * h) shift[k] = -(lo + hi) / 2;
      else if (lo < -h) shift[k] = -h - lo;
      else if (hi > h) shift[k] = h - hi;
    }
    for (const id of mol.atomIds) positions.set(id, add(positions.get(id), shift));
  }
  return positions;
}
