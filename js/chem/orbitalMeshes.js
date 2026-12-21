/**
 * Triangle meshes for drawing orbitals (DOM-free; runs in a Web Worker or on the main thread).
 *
 *  - Boundary surface of one orbital: the surface |ψ|² = t enclosing a chosen share of the
 *    probability (the textbook "90 % surface").
 *  - Overlap volume of two bonded orbitals: the surface of the overlap density ψA·ψB that
 *    encloses OVERLAP_ENCLOSED of its positive part. ψA·ψB is where the bonding electron density
 *    builds up; it is positive only where the phases match, so anti-bonding regions never show.
 *    σ volumes can be clipped so that the space around an atom is shared out between its σ bonds
 *    (see sigmaClip): two bonds on one atom then meet along a plane instead of crossing, as the
 *    bond basins of the electron localization function (ELF) do.
 */
import { densityThreshold, makePsi } from './orbitals.js';
import { surfaceNets, sampleGrid } from './isosurface.js';

export const OVERLAP_ENCLOSED = 0.6;
const SHAPE_RES = 60;
const OVERLAP_CELL = 0.06;     // Å
const OVERLAP_MAX_RES = 48;
const OUTSIDE = -30;           // field value standing for "no density" (log scale)
const CLIP_GAP = 0.03;         // Å, half the gap left between neighbouring bond volumes
const CLIP_SLOPE = 25;         // log-units per Å: makes the clip plane as sharp as the density surface

/**
 * Clip planes giving each σ bond on an atom the directions closer to its own axis than to the
 * atom's other σ bonds. A point x belongs to bond `own` when u·own ≥ u·other for u = x − atom,
 * i.e. it lies on the own side of the plane through the atom with normal own − other.
 * @param {number[]} origin  atom position
 * @param {number[]} own     unit vector along this bond, away from the atom
 * @param {number[][]} others unit vectors along the atom's other σ bonds
 * @returns {{origin, normal}[]} planes; signed distance (x − origin)·normal > 0 is inside
 */
export function sigmaClip(origin, own, others) {
  const planes = [];
  for (const other of others) {
    const n = own.map((v, k) => v - other[k]);
    const len = Math.hypot(...n);
    if (len < 1e-6) continue; // same direction: nothing to separate
    planes.push({ origin, normal: n.map(v => v / len) });
  }
  return planes;
}

/** Signed distance (Å) to the nearest clip plane, minus the gap; positive inside all planes. */
function clipDistance(planes, x, y, z) {
  let d = Infinity;
  for (const { origin: o, normal: n } of planes)
    d = Math.min(d, (x - o[0]) * n[0] + (y - o[1]) * n[1] + (z - o[2]) * n[2] - CLIP_GAP);
  return d;
}

/**
 * @param orb       orbital {n, zeff, s, p}
 * @param enclosed  share of probability inside the surface
 * @returns {{ positions, normals, indices, phases, threshold, radius }} typed arrays + scalars
 */
export function buildOrbitalShape(orb, enclosed, res = SHAPE_RES) {
  const { threshold, radius } = densityThreshold(orb, enclosed);
  const R = radius * 1.12 + 0.05;
  const f = makePsi(orb);
  const logT = Math.log(threshold);
  const field = (x, y, z) => {
    const v = f(x, y, z);
    return v === 0 ? OUTSIDE : Math.log(v * v) - logT;
  };
  const mesh = surfaceNets(field, [-R, -R, -R], [R, R, R], [res, res, res]);
  const phases = new Float32Array(mesh.positions.length / 3);
  for (let i = 0; i < phases.length; i++) phases[i] = f(mesh.positions[3 * i], mesh.positions[3 * i + 1], mesh.positions[3 * i + 2]) >= 0 ? 1 : -1;
  return { ...mesh, phases, threshold, radius: R };
}

/**
 * Overlap volume of orbital A (nucleus at posA) and orbital B (at posB), in world coordinates.
 * The level is chosen on the unclipped overlap density, so clipping only cuts the volume where it
 * would reach into a neighbouring bond's share of space; it does not change the lens elsewhere.
 * Returns null when the orbitals do not overlap (no positive overlap density).
 * @param {{origin, normal}[]} [clip] planes from sigmaClip() for both atoms of the bond
 */
export function buildOverlapMesh(orbA, posA, orbB, posB, enclosed = OVERLAP_ENCLOSED, clip = []) {
  const ra = densityThreshold(orbA, 0.95, 3000).radius * 1.1;
  const rb = densityThreshold(orbB, 0.95, 3000).radius * 1.1;
  const lo = [0, 1, 2].map(k => Math.max(posA[k] - ra, posB[k] - rb));
  const hi = [0, 1, 2].map(k => Math.min(posA[k] + ra, posB[k] + rb));
  if (lo.some((v, k) => v >= hi[k])) return null;
  const res = [0, 1, 2].map(k => Math.max(8, Math.min(OVERLAP_MAX_RES, Math.ceil((hi[k] - lo[k]) / OVERLAP_CELL))));

  const fa = makePsi(orbA), fb = makePsi(orbB);
  const product = (x, y, z) => fa(x - posA[0], y - posA[1], z - posA[2]) * fb(x - posB[0], y - posB[1], z - posB[2]);
  const raw = sampleGrid(product, lo, hi, res);

  // Level τ such that {ψAψB ≥ τ} holds `enclosed` of the positive overlap density on the grid.
  const positive = Array.from(raw).filter(v => v > 0).sort((a, b) => b - a);
  const total = positive.reduce((s, v) => s + v, 0);
  if (total === 0) return null;
  let acc = 0, tau = positive[positive.length - 1];
  for (const v of positive) {
    acc += v;
    if (acc >= enclosed * total) { tau = v; break; }
  }
  const logTau = Math.log(tau);
  const density = v => (v > 0 ? Math.log(v) - logTau : OUTSIDE);
  const field = clip.length
    ? (x, y, z) => Math.min(density(product(x, y, z)), CLIP_SLOPE * clipDistance(clip, x, y, z))
    : (x, y, z) => density(product(x, y, z));
  const values = raw.map(density);
  if (clip.length) {
    const planes = sampleGrid((x, y, z) => CLIP_SLOPE * clipDistance(clip, x, y, z), lo, hi, res);
    for (let i = 0; i < values.length; i++) values[i] = Math.min(values[i], planes[i]);
  }
  const mesh = surfaceNets(field, lo, hi, res, values);
  if (mesh.indices.length === 0) return null;
  return { ...mesh, phases: new Float32Array(mesh.positions.length / 3).fill(1) };
}

/**
 * Region lying inside the boundary surfaces of both orbitals: where orbital A (surface enclosing
 * `enclosedA` of its probability, nucleus at posA) reaches into orbital B. Used for the slight
 * overlap in a hydrogen bond. Returns null if the surfaces do not intersect.
 */
export function buildIntersectionMesh(orbA, posA, enclosedA, orbB, posB, enclosedB) {
  const a = densityThreshold(orbA, enclosedA), b = densityThreshold(orbB, enclosedB);
  const pad = 2 * OVERLAP_CELL; // the mesh must close inside the box
  const lo = [0, 1, 2].map(k => Math.max(posA[k] - a.radius, posB[k] - b.radius) - pad);
  const hi = [0, 1, 2].map(k => Math.min(posA[k] + a.radius, posB[k] + b.radius) + pad);
  if (lo.some((v, k) => v >= hi[k])) return null;
  const res = [0, 1, 2].map(k => Math.max(16, Math.min(OVERLAP_MAX_RES, Math.ceil((hi[k] - lo[k]) / (OVERLAP_CELL / 2)))));
  const fa = makePsi(orbA), fb = makePsi(orbB);
  const inside = (psi, threshold) => (psi === 0 ? OUTSIDE : Math.log((psi * psi) / threshold));
  const field = (x, y, z) => Math.min(
    inside(fa(x - posA[0], y - posA[1], z - posA[2]), a.threshold),
    inside(fb(x - posB[0], y - posB[1], z - posB[2]), b.threshold));
  const mesh = surfaceNets(field, lo, hi, res);
  if (mesh.indices.length === 0) return null;
  return { ...mesh, phases: new Float32Array(mesh.positions.length / 3).fill(1) };
}
