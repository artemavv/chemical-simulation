/**
 * Orbitals of atoms inside a molecule (after Start), built from the frames of buildGeometry():
 * hybrid orbitals ψ = a·ns + b·np(dir) for σ bonds and lone pairs, pure p orbitals for π bonds,
 * pure s/p for terminal atoms. Directions are in world orientation (no rotation needed).
 * DOM-free; orbital objects are compatible with psi()/sampleOrbital().
 *
 * Orbital: { id, label, n, zeff, s, p:[x,y,z], kind:'s'|'p'|'hybrid', shell:'core'|'valence',
 *            role:'sigma'|'pi'|'lone'|'radical'|'empty'|'core', neighborId?, piIndex?, electrons }
 * `electrons` counts this atom's own electrons: a σ or π bond orbital holds 1 (the partner adds the other).
 */
import { atomicOrbitals, slaterZeff } from './orbitals.js';
import { getElement } from '../data/elements.js';
import { scale, dot } from './vec.js';

/** s and p coefficients of an spⁿ hybrid: a² = 1/(n+1), b² = n/(n+1). */
export const HYBRID_COEFFICIENTS = {
  sp: [Math.SQRT1_2, Math.SQRT1_2],
  sp2: [1 / Math.sqrt(3), Math.sqrt(2 / 3)],
  sp3: [0.5, Math.sqrt(3) / 2],
};

const SUPERSCRIPT = { sp: 'sp', sp2: 'sp²', sp3: 'sp³' };
const ELECTRONS = { sigma: 1, pi: 1, lone: 2, radical: 1, empty: 0 };

/**
 * @param analysis  result of analyze()
 * @param geometry  result of buildGeometry()
 * @param symbols   Map atomId → element symbol
 * @returns Map atomId → Orbital[] for every atom that has at least one bond
 */
export function bondedOrbitals(analysis, geometry, symbols) {
  const result = new Map();
  for (const [id, info] of analysis.atoms) {
    if (info.sigma === 0) continue;
    const symbol = symbols.get(id);
    const frame = geometry.frames.get(id);
    const n = getElement(symbol).valenceShell;
    const zeff = slaterZeff(symbol, n);
    const core = atomicOrbitals(symbol).filter(o => o.shell === 'core').map(o => ({ ...o, role: 'core' }));
    const valence = [];
    const make = (props) => {
      const o = { n, zeff, shell: 'valence', ...props };
      o.electrons = ELECTRONS[o.role];
      o.id = `${o.role}${valence.length}`;
      valence.push(o);
    };
    const pureS = { s: 1, p: [0, 0, 0], kind: 's' };
    const pureP = dir => ({ s: 0, p: dir, kind: 'p' });
    const roleOf = d => (d.kind === 'bond' ? 'sigma' : d.kind);

    if (frame.hybridization === 's') {
      // Hydrogen: its 1s orbital forms the σ bond.
      const bond = frame.domains.find(d => d.kind === 'bond');
      make({ ...pureS, role: 'sigma', neighborId: bond.neighborId, label: `${n}s` });
    } else if (frame.hybridization === 'p') {
      // Terminal atom, no hybridization: σ from the p orbital along the bond, π from the
      // perpendicular p orbitals, lone pairs in s and the remaining p orbitals.
      const { u, v, w } = frame.axes;
      const used = new Set();
      for (const d of frame.domains) {
        if (d.kind === 'bond') { make({ ...pureP(u), role: 'sigma', neighborId: d.neighborId, label: `${n}p` }); used.add('u'); }
        else if (d.dir === null) { make({ ...pureS, role: d.kind, label: `${n}s` }); used.add('s'); }
        else { make({ ...pureP(d.dir), role: d.kind, label: `${n}p` }); used.add(sameAxis(d.dir, v) ? 'v' : 'w'); }
      }
      frame.pi.forEach(pi => { make({ ...pureP(pi.dir), role: 'pi', neighborId: pi.neighborId, label: `${n}p` }); used.add(sameAxis(pi.dir, v) ? 'v' : 'w'); });
      if (!used.has('s')) make({ ...pureS, role: 'empty', label: `${n}s` });
      if (!used.has('v')) make({ ...pureP(v), role: 'empty', label: `${n}p` });
      if (!used.has('w')) make({ ...pureP(w), role: 'empty', label: `${n}p` });
    } else {
      // Hybridized central atom: one hybrid per σ domain (bond, lone pair, unpaired electron).
      const [a, b] = HYBRID_COEFFICIENTS[frame.hybridization];
      for (const d of frame.domains) {
        make({ s: a, p: scale(d.dir, b), kind: 'hybrid', role: roleOf(d), neighborId: d.neighborId,
          label: SUPERSCRIPT[frame.hybridization] });
      }
      // Unhybridized p orbitals: π bonds, or empty.
      const { v, w } = frame.axes;
      const spare = frame.hybridization === 'sp' ? [v, w] : frame.hybridization === 'sp2' ? [w] : [];
      frame.pi.forEach(pi => make({ ...pureP(pi.dir), role: 'pi', neighborId: pi.neighborId, label: `${n}p` }));
      spare.slice(frame.pi.length).forEach(dir => make({ ...pureP(dir), role: 'empty', label: `${n}p` }));
    }
    result.set(id, [...core, ...valence]);
  }

  // Number the π orbitals per bond and give partners the same sign, so their positive lobes overlap.
  for (const [id, orbitals] of result) {
    const counter = new Map();
    for (const o of orbitals) {
      if (o.role !== 'pi') continue;
      o.piIndex = counter.get(o.neighborId) ?? 0;
      counter.set(o.neighborId, o.piIndex + 1);
    }
  }
  for (const [id, orbitals] of result) {
    for (const o of orbitals) {
      if (o.role !== 'pi' || id > o.neighborId) continue;
      const partner = partnerOrbital(result, id, o);
      if (partner && dot(o.p, partner.p) < 0) partner.p = scale(partner.p, -1);
    }
  }
  return result;
}

/** The orbital on the neighbouring atom that overlaps with `orb` (same σ bond, or same π pair). */
export function partnerOrbital(orbitalsByAtom, atomId, orb) {
  if (orb.role !== 'sigma' && orb.role !== 'pi') return null;
  return orbitalsByAtom.get(orb.neighborId)?.find(o =>
    o.role === orb.role && o.neighborId === atomId && (orb.role === 'sigma' || o.piIndex === orb.piIndex)) ?? null;
}

function sameAxis(a, b) {
  return Math.abs(dot(a, b)) > 0.999;
}
