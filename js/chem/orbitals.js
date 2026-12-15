/**
 * Atomic orbitals: hydrogen-like wavefunctions with Slater effective nuclear charge,
 * and exact Monte-Carlo sampling of |ψ|² for drawing fuzzy clouds.
 *
 * DOM-free. Lengths in Å. An orbital is any combination ψ = a·ns + b·np(v̂) of one shell,
 * which covers pure s, pure p and the sp/sp²/sp³ hybrids used later.
 */
import { getElement } from '../data/elements.js';

export const BOHR = 0.529177; // Å
const Y00 = 1 / (2 * Math.sqrt(Math.PI));
const P_NORM = Math.sqrt(3 / (4 * Math.PI));
const FOUR_PI = 4 * Math.PI;

/** Subshell filling order; sufficient up to argon. */
const FILL_ORDER = [[1, 0], [2, 0], [2, 1], [3, 0], [3, 1]];

/**
 * Normalized hydrogen-like radial function R_nl(r) for effective charge zeff (r in Å).
 * Sign convention: positive at large r, so hybrids built as a·s + b·p have their big lobe along +p.
 */
export function radial(n, l, zeff, r) {
  const rho = (zeff * r) / BOHR;
  const k = Math.pow(zeff / BOHR, 1.5);
  switch (`${n}${l}`) {
    case '10': return k * 2 * Math.exp(-rho);
    case '20': return -k / (2 * Math.SQRT2) * (2 - rho) * Math.exp(-rho / 2);
    case '21': return k / (2 * Math.sqrt(6)) * rho * Math.exp(-rho / 2);
    case '30': return k * 2 / (81 * Math.sqrt(3)) * (27 - 18 * rho + 2 * rho * rho) * Math.exp(-rho / 3);
    case '31': return k * 4 / (81 * Math.sqrt(6)) * (rho * rho - 6 * rho) * Math.exp(-rho / 3);
    default: throw new Error(`Radial function not implemented for n=${n}, l=${l}`);
  }
}

/** Ground-state subshell occupancy, e.g. C → [{n:1,l:0,electrons:2}, {n:2,l:0,electrons:2}, {n:2,l:1,electrons:2}]. */
export function subshells(symbol) {
  let left = getElement(symbol).Z;
  const out = [];
  for (const [n, l] of FILL_ORDER) {
    if (left <= 0) break;
    const electrons = Math.min(left, 2 * (2 * l + 1));
    out.push({ n, l, electrons });
    left -= electrons;
  }
  if (left > 0) throw new Error(`Configuration for ${symbol} exceeds supported subshells`);
  return out;
}

/** Slater's rules effective nuclear charge for an electron in shell n (s and p share a group). */
export function slaterZeff(symbol, n) {
  const shells = subshells(symbol);
  const count = pred => shells.filter(pred).reduce((sum, s) => sum + s.electrons, 0);
  const same = count(s => s.n === n) - 1;
  let shielding = same * (n === 1 ? 0.30 : 0.35);
  if (n > 1) shielding += 0.85 * count(s => s.n === n - 1) + 1.0 * count(s => s.n < n - 1);
  return getElement(symbol).Z - shielding;
}

const P_AXES = [['x', [1, 0, 0]], ['y', [0, 1, 0]], ['z', [0, 0, 1]]];
const SUB = { x: 'ₓ', y: 'ᵧ', z: 'z' };

/** Hund's rule: spread p electrons singly over x, y, z before pairing. */
export function hundOccupancy(electrons, slots = 3) {
  return Array.from({ length: slots }, (_, i) => (i < electrons ? 1 : 0) + (i < electrons - slots ? 1 : 0));
}

/**
 * Orbitals of an isolated atom in its ground state, in the atom's local frame.
 * @returns {Array<{id, label, n, kind:'s'|'p', axis, s:number, p:number[], zeff, electrons, shell:'core'|'valence'}>}
 */
export function atomicOrbitals(symbol) {
  const { valenceShell } = getElement(symbol);
  const orbitals = [];
  for (const { n, l, electrons } of subshells(symbol)) {
    const zeff = slaterZeff(symbol, n);
    const shell = n === valenceShell ? 'valence' : 'core';
    if (l === 0) {
      orbitals.push({ id: `${n}s`, label: `${n}s`, n, kind: 's', axis: null, s: 1, p: [0, 0, 0], zeff, electrons, shell });
    } else {
      const occ = hundOccupancy(electrons);
      P_AXES.forEach(([axis, v], i) => orbitals.push({
        id: `${n}p${axis}`, label: `${n}p${SUB[axis]}`, n, kind: 'p', axis, s: 0, p: v, zeff, electrons: occ[i], shell,
      }));
    }
  }
  return orbitals;
}

/** Wavefunction value at a point in the orbital's local frame (Å). */
export function psi(orb, x, y, z) {
  const r = Math.max(Math.hypot(x, y, z), 1e-9);
  let value = 0;
  if (orb.s !== 0) value += orb.s * radial(orb.n, 0, orb.zeff, r) * Y00;
  const pr = orb.p[0] * x + orb.p[1] * y + orb.p[2] * z;
  if (pr !== 0) value += radial(orb.n, 1, orb.zeff, r) * P_NORM * (pr / r);
  return value;
}

export function density(orb, x, y, z) {
  const v = psi(orb, x, y, z);
  return v * v;
}

/* ---------------------------------------------------------------- sampling */

const radialSamplers = new Map();

/** Inverse-CDF sampler for the radial distribution r²·R_nl(r)². */
function radialSampler(n, l, zeff) {
  const key = `${n}|${l}|${zeff.toFixed(4)}`;
  let sampler = radialSamplers.get(key);
  if (sampler) return sampler;

  const N = 4096;
  const rMax = (12 * n * n * BOHR) / zeff;
  const dr = rMax / N;
  const cdf = new Float64Array(N + 1);
  let prev = 0;
  for (let i = 1; i <= N; i++) {
    const r = i * dr;
    const R = radial(n, l, zeff, r);
    const f = r * r * R * R;
    cdf[i] = cdf[i - 1] + 0.5 * (prev + f) * dr;
    prev = f;
  }
  const total = cdf[N];
  for (let i = 0; i <= N; i++) cdf[i] /= total;

  sampler = u => {
    let lo = 0, hi = N;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (cdf[mid] < u) lo = mid; else hi = mid;
    }
    const span = cdf[hi] - cdf[lo];
    const t = span > 0 ? (u - cdf[lo]) / span : 0;
    return (lo + t) * dr;
  };
  radialSamplers.set(key, sampler);
  return sampler;
}

/** Small fast seeded PRNG (mulberry32). */
export function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export function hashString(str) {
  let h = 2166136261;
  for (let i = 0; i < str.length; i++) h = Math.imul(h ^ str.charCodeAt(i), 16777619);
  return h >>> 0;
}

/**
 * Draws `count` independent points distributed as |ψ|² (rejection sampling).
 *
 * Proposal q = a²·|s|² + b²·R_p²/4π (a normalized mixture: pick s or p radial distribution,
 * uniform direction). Since |ψ|² ≤ 2(a²|s|² + 3b²R_p²/4π) ≤ 6q, accepting with probability
 * |ψ|²/(6q) yields exact samples with ≥ 1/6 acceptance.
 *
 * With `enclosed` < 1, only the densest region holding that fraction of the probability is kept
 * (the textbook "90% boundary surface"): we oversample and keep the highest-|ψ|² points.
 *
 * @returns {{positions: Float32Array, phases: Float32Array}} positions xyz-interleaved, phases ±1
 */
export function sampleOrbital(orb, count, seed = 1, { enclosed = 1 } = {}) {
  if (enclosed < 1) {
    const full = sampleOrbital(orb, Math.ceil(count / enclosed), seed);
    const n = full.phases.length;
    const dens = new Float64Array(n);
    for (let i = 0; i < n; i++) dens[i] = density(orb, full.positions[3 * i], full.positions[3 * i + 1], full.positions[3 * i + 2]);
    const order = Array.from({ length: n }, (_, i) => i).sort((i, j) => dens[j] - dens[i]);
    const keep = Math.min(count, n);
    const positions = new Float32Array(keep * 3);
    const phases = new Float32Array(keep);
    // Keep the original (random) order of the selected points.
    const selected = order.slice(0, keep).sort((i, j) => i - j);
    selected.forEach((src, dst) => {
      positions.set(full.positions.subarray(3 * src, 3 * src + 3), 3 * dst);
      phases[dst] = full.phases[src];
    });
    return { positions, phases };
  }

  const rng = mulberry32(seed);
  const b = Math.hypot(orb.p[0], orb.p[1], orb.p[2]);
  const norm = Math.hypot(orb.s, b) || 1;
  const a = orb.s / norm;
  const bn = b / norm;
  const a2 = a * a;
  const b2 = bn * bn;
  const dir = b > 0 ? orb.p.map(v => v / b) : [0, 0, 1];
  const sampleS = a2 > 0 ? radialSampler(orb.n, 0, orb.zeff) : null;
  const sampleP = b2 > 0 ? radialSampler(orb.n, 1, orb.zeff) : null;

  const positions = new Float32Array(count * 3);
  const phases = new Float32Array(count);
  let accepted = 0;
  const maxTries = count * 100;
  for (let tries = 0; accepted < count && tries < maxTries; tries++) {
    const r = rng() < a2 ? sampleS(rng()) : sampleP(rng());
    const uz = 2 * rng() - 1;
    const phi = 2 * Math.PI * rng();
    const sxy = Math.sqrt(1 - uz * uz);
    const ux = sxy * Math.cos(phi);
    const uy = sxy * Math.sin(phi);

    const Rs = sampleS ? radial(orb.n, 0, orb.zeff, r) : 0;
    const Rp = sampleP ? radial(orb.n, 1, orb.zeff, r) : 0;
    const q = (a2 * Rs * Rs + b2 * Rp * Rp) / FOUR_PI;
    const value = a * Rs * Y00 + bn * Rp * P_NORM * (ux * dir[0] + uy * dir[1] + uz * dir[2]);
    if (rng() * 6 * q >= value * value) continue;

    positions[accepted * 3] = r * ux;
    positions[accepted * 3 + 1] = r * uy;
    positions[accepted * 3 + 2] = r * uz;
    phases[accepted] = value >= 0 ? 1 : -1;
    accepted++;
  }
  if (accepted < count) {
    return { positions: positions.slice(0, accepted * 3), phases: phases.slice(0, accepted) };
  }
  return { positions, phases };
}

/**
 * Density level of the boundary surface that encloses `enclosed` of the probability, and the
 * largest distance from the nucleus inside it. Estimated from `samples` exact |ψ|² samples:
 * the region {|ψ|² ≥ t} holds the fraction of samples whose density is ≥ t.
 * @returns {{ threshold: number, radius: number }}
 */
export function densityThreshold(orb, enclosed = 0.9, samples = 8000, seed = 12345) {
  const { positions } = sampleOrbital(orb, Math.round(samples * enclosed), seed, { enclosed });
  let threshold = Infinity, radius = 0;
  for (let i = 0; i < positions.length; i += 3) {
    const [x, y, z] = [positions[i], positions[i + 1], positions[i + 2]];
    threshold = Math.min(threshold, density(orb, x, y, z));
    radius = Math.max(radius, Math.hypot(x, y, z));
  }
  return { threshold, radius };
}

/**
 * Fast evaluator of ψ for one orbital (constants precomputed); same values as psi(orb, …).
 * Used for building surfaces, where ψ is evaluated hundreds of thousands of times.
 */
export function makePsi(orb) {
  const { n, zeff } = orb;
  const k = Math.pow(zeff / BOHR, 1.5);
  const zr = zeff / BOHR;
  const s = orb.s * Y00;
  const [px, py, pz] = orb.p.map(v => v * P_NORM);
  const hasS = orb.s !== 0, hasP = px !== 0 || py !== 0 || pz !== 0;
  let Rs, Rp;
  switch (n) {
    case 1:
      Rs = r => k * 2 * Math.exp(-zr * r);
      Rp = () => 0;
      break;
    case 2: {
      const cs = -k / (2 * Math.SQRT2), cp = k / (2 * Math.sqrt(6));
      Rs = r => { const rho = zr * r; return cs * (2 - rho) * Math.exp(-rho / 2); };
      Rp = r => { const rho = zr * r; return cp * rho * Math.exp(-rho / 2); };
      break;
    }
    case 3: {
      const cs = k * 2 / (81 * Math.sqrt(3)), cp = k * 4 / (81 * Math.sqrt(6));
      Rs = r => { const rho = zr * r; return cs * (27 - 18 * rho + 2 * rho * rho) * Math.exp(-rho / 3); };
      Rp = r => { const rho = zr * r; return cp * (rho * rho - 6 * rho) * Math.exp(-rho / 3); };
      break;
    }
    default: throw new Error(`n=${n} not supported`);
  }
  return (x, y, z) => {
    const r = Math.max(Math.sqrt(x * x + y * y + z * z), 1e-9);
    let v = hasS ? s * Rs(r) : 0;
    if (hasP) v += Rp(r) * (px * x + py * y + pz * z) / r;
    return v;
  };
}
