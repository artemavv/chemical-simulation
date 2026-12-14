/**
 * Bond perception: decides which covalent bonds the placed atoms form, their order (σ/π count),
 * lone pairs, hybridization, and explains what cannot bond. DOM-free.
 *
 * Model (qualitative, octet rule): every atom forms `valence` bonds (H 1, C 4, N 3, O 2, F/Cl 1,
 * noble gases 0). Atoms with valence ≥ 2 form the "backbone"; valence-1 atoms are terminal.
 *  1. Backbone σ bonds: minimum spanning tree over backbone atoms by distance (capacity-limited).
 *  2. Terminal atoms attach to the nearest backbone atom with free valence; local search moves
 *     them between backbone atoms when that leaves fewer unpaired electrons (e.g. H–C≡N, not H–N=C).
 *  3. Remaining free valence on neighbouring backbone atoms becomes π bonds (optimal on a tree:
 *     peel leaves first), up to a triple bond.
 *  4. Leftover terminal atoms pair up with each other (H₂, HCl, Cl₂ …).
 * Every subset of the backbone tree is tried (so separate molecules are possible) and the best
 * structure wins: fewest unpaired electrons → most bonds → closest to the student's placement.
 * Atoms farther apart than `cutoff` never bond. Rings are not formed (stage-1 limitation).
 */
import { getElement } from '../data/elements.js';
import { bondLength, bondEnergy } from './bondData.js';
import { distance } from './vec.js';

export const BOND_CUTOFF = 3.5; // Å
const MAX_ENUMERATED_EDGES = 8;

/**
 * @param {Array<{id:number, symbol:string, position:number[]}>} atoms
 * @returns {Analysis} see `finalize` for the shape
 */
export function analyze(atoms, { cutoff = BOND_CUTOFF } = {}) {
  const n = atoms.length;
  const els = atoms.map(a => getElement(a.symbol));
  const cap = els.map(e => e.valence);
  const dist = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => distance(atoms[i].position, atoms[j].position)));
  const near = (i, j) => i !== j && dist[i][j] <= cutoff;

  const backbone = [...Array(n).keys()].filter(i => cap[i] >= 2);
  const terminals = [...Array(n).keys()].filter(i => cap[i] === 1);

  // 1. Capacity-limited minimum spanning forest over backbone atoms (Kruskal).
  const parent = [...Array(n).keys()];
  const find = i => (parent[i] === i ? i : (parent[i] = find(parent[i])));
  const deg = new Array(n).fill(0);
  const tree = [];
  const pairs = [];
  for (const i of backbone) for (const j of backbone) if (i < j && near(i, j)) pairs.push([i, j]);
  pairs.sort((p, q) => dist[p[0]][p[1]] - dist[q[0]][q[1]]);
  for (const [i, j] of pairs) {
    if (find(i) === find(j) || deg[i] >= cap[i] || deg[j] >= cap[j]) continue;
    parent[find(i)] = find(j);
    deg[i]++; deg[j]++;
    tree.push([i, j]);
  }

  // Try subsets of the tree (dropping edges splits molecules); fall back to drop-one variants.
  const subsets = [];
  if (tree.length <= MAX_ENUMERATED_EDGES) {
    for (let mask = 0; mask < 1 << tree.length; mask++) subsets.push(tree.filter((_, k) => !(mask & (1 << k))));
  } else {
    subsets.push(tree, ...tree.map((_, k) => tree.filter((__, m) => m !== k)));
  }

  let best = null;
  for (const edges of subsets) {
    const candidate = buildStructure(edges, { n, cap, dist, near, backbone, terminals, els });
    if (!best || better(candidate.score, best.score)) best = candidate;
  }
  return finalize(best, { atoms, els, cap, dist, near, cutoff });
}

/** Lexicographic score: fewer unpaired electrons, more bonds, closer to the placement. */
function better(a, b) {
  if (a.unpaired !== b.unpaired) return a.unpaired < b.unpaired;
  if (a.bondOrder !== b.bondOrder) return a.bondOrder > b.bondOrder;
  return a.distanceCost < b.distanceCost - 1e-9;
}

function buildStructure(backboneEdges, ctx) {
  const { n, cap, dist, near, backbone, terminals, els } = ctx;
  const sigmaDeg = new Array(n).fill(0);
  for (const [i, j] of backboneEdges) { sigmaDeg[i]++; sigmaDeg[j]++; }

  // 2. Attach terminals greedily by distance (complete bipartite → greedy attaches the maximum).
  const assign = new Map();
  const options = [];
  for (const t of terminals) for (const b of backbone) if (near(t, b)) options.push([t, b]);
  options.sort((p, q) => dist[p[0]][p[1]] - dist[q[0]][q[1]]);
  for (const [t, b] of options) {
    if (assign.has(t) || sigmaDeg[b] >= cap[b]) continue;
    assign.set(t, b);
    sigmaDeg[b]++;
  }

  let current = evaluate(backboneEdges, assign, ctx);
  // Local search: move a terminal to another backbone atom if that scores better.
  for (let improved = true, guard = 0; improved && guard < 50; guard++) {
    improved = false;
    for (const [t, b] of [...assign]) {
      for (const b2 of backbone) {
        if (b2 === b || !near(t, b2) || sigmaDeg[b2] >= cap[b2]) continue;
        assign.set(t, b2); sigmaDeg[b]--; sigmaDeg[b2]++;
        const trial = evaluate(backboneEdges, assign, ctx);
        if (better(trial.score, current.score)) {
          current = trial;
          improved = true;
          break;
        }
        assign.set(t, b); sigmaDeg[b]++; sigmaDeg[b2]--;
      }
    }
  }
  return current;
}

function evaluate(backboneEdges, assign, ctx) {
  const { n, cap, dist, near, terminals } = ctx;
  const order = new Map(); // "i|j" (i<j) -> bond order
  const k = (i, j) => (i < j ? `${i}|${j}` : `${j}|${i}`);
  const left = cap.slice();
  for (const [i, j] of backboneEdges) { order.set(k(i, j), 1); left[i]--; left[j]--; }
  for (const [t, b] of assign) { order.set(k(t, b), 1); left[t]--; left[b]--; }

  // 3. π bonds on the backbone forest: peel leaves (optimal b-matching on trees).
  const adj = new Map();
  for (const [i, j] of backboneEdges) {
    if (!adj.has(i)) adj.set(i, new Set());
    if (!adj.has(j)) adj.set(j, new Set());
    adj.get(i).add(j); adj.get(j).add(i);
  }
  const queue = [...adj.keys()].filter(i => adj.get(i).size === 1);
  while (queue.length) {
    const x = queue.shift();
    if (adj.get(x).size !== 1) continue;
    const [y] = adj.get(x);
    const key = k(x, y);
    const add = Math.min(left[x], left[y], 3 - order.get(key));
    if (add > 0) { order.set(key, order.get(key) + add); left[x] -= add; left[y] -= add; }
    adj.get(x).delete(y);
    adj.get(y).delete(x);
    if (adj.get(y).size === 1) queue.push(y);
  }

  // 4. Pair leftover terminals with each other.
  const free = terminals.filter(t => !assign.has(t));
  const tPairs = [];
  for (const a of free) for (const b of free) if (a < b && near(a, b)) tPairs.push([a, b]);
  tPairs.sort((p, q) => dist[p[0]][p[1]] - dist[q[0]][q[1]]);
  for (const [a, b] of tPairs) {
    if (left[a] === 0 || left[b] === 0) continue;
    order.set(k(a, b), 1); left[a]--; left[b]--;
  }

  let bondOrder = 0, distanceCost = 0;
  for (const [key, o] of order) {
    const [i, j] = key.split('|').map(Number);
    bondOrder += o;
    distanceCost += dist[i][j] / (ctx.els[i].covalentRadius / 100 + ctx.els[j].covalentRadius / 100);
  }
  const unpaired = left.reduce((s, v) => s + v, 0);
  return { order, left, score: { unpaired, bondOrder, distanceCost } };
}

const HYBRID_LABEL = { s: 's', p: 'p', sp: 'sp', sp2: 'sp²', sp3: 'sp³' };
export const hybridLabel = h => (h ? HYBRID_LABEL[h] : '—');

function finalize(structure, { atoms, els, cap, near, cutoff }) {
  const n = atoms.length;
  const bonds = [];
  const neighbors = Array.from({ length: n }, () => []);
  const sumOrder = new Array(n).fill(0);
  for (const [key, order] of structure.order) {
    const [i, j] = key.split('|').map(Number);
    const a = atoms[i], b = atoms[j];
    bonds.push({
      a: a.id, b: b.id, order, sigma: 1, pi: order - 1,
      length: bondLength(a.symbol, b.symbol, order),
      energy: bondEnergy(a.symbol, b.symbol, order),
    });
    neighbors[i].push(j); neighbors[j].push(i);
    sumOrder[i] += order; sumOrder[j] += order;
  }
  bonds.sort((p, q) => p.a - q.a || p.b - q.b);

  const atomInfo = new Map();
  atoms.forEach((atom, i) => {
    const el = els[i];
    const unpaired = structure.left[i];
    const lonePairs = (el.valenceElectrons - sumOrder[i] - unpaired) / 2;
    const nb = neighbors[i].length;
    let hybridization = null;
    if (cap[i] > 0 && nb > 0) {
      if (el.valenceShell === 1) hybridization = 's';
      else if (nb === 1) hybridization = 'p'; // terminal atom: σ from a pure p orbital
      else hybridization = ['sp', 'sp', 'sp', 'sp2', 'sp3'][Math.min(4, nb + lonePairs + unpaired)];
    }
    atomInfo.set(atom.id, {
      id: atom.id, symbol: atom.symbol,
      neighbors: neighbors[i].map(j => atoms[j].id),
      sigma: nb, pi: sumOrder[i] - nb, lonePairs, unpaired, hybridization,
      stericNumber: nb + lonePairs + unpaired,
    });
  });

  // Molecules = connected components of the bond graph.
  const seen = new Array(n).fill(false);
  const molecules = [];
  for (let s = 0; s < n; s++) {
    if (seen[s]) continue;
    const comp = [];
    const stack = [s];
    seen[s] = true;
    while (stack.length) {
      const x = stack.pop();
      comp.push(x);
      for (const y of neighbors[x]) if (!seen[y]) { seen[y] = true; stack.push(y); }
    }
    comp.sort((p, q) => atoms[p].id - atoms[q].id);
    const atomIds = comp.map(i => atoms[i].id);
    const idSet = new Set(atomIds);
    const molBonds = bonds.filter(b => idSet.has(b.a));
    const { formula, name } = describeFormula(comp.map(i => atoms[i].symbol));
    molecules.push({
      atomIds, formula, name, bonds: molBonds, isolated: comp.length === 1,
      sigma: molBonds.length, pi: molBonds.reduce((s, b) => s + b.pi, 0),
    });
  }

  // Explanations.
  const issues = [];
  atoms.forEach((atom, i) => {
    const el = els[i];
    const info = atomInfo.get(atom.id);
    if (cap[i] === 0) {
      issues.push({ code: 'noble-gas', severity: 'info', atomIds: [atom.id],
        message: `${el.name} (${el.configuration}) has a completely filled outer shell, so it forms no covalent bonds.` });
    } else if (info.sigma === 0) {
      const partner = atoms.some((_, j) => near(i, j) && cap[j] > 0);
      issues.push(partner
        ? { code: 'no-free-valence', severity: 'warning', atomIds: [atom.id],
            message: `${el.name} found no partner: all atoms near it have already used their bonds.` }
        : { code: 'too-far', severity: 'warning', atomIds: [atom.id],
            message: `${el.name} has no atom it can bond with within ${cutoff} Å. Move it closer to another atom.` });
    } else if (info.unpaired > 0) {
      issues.push({ code: 'unpaired', severity: 'warning', atomIds: [atom.id],
        message: `${el.name} still has ${info.unpaired} unpaired electron${info.unpaired > 1 ? 's' : ''} ` +
          `(a radical). Add atoms to complete its ${el.valence} bonds, e.g. hydrogen.` });
    }
  });

  return {
    bonds, atoms: atomInfo, molecules, issues,
    sigma: bonds.length,
    pi: bonds.reduce((s, b) => s + b.pi, 0),
    ok: bonds.length > 0,
  };
}

/* ------------------------------------------------------------------ formulas */

const SUBSCRIPT = '₀₁₂₃₄₅₆₇₈₉';
const subscriptDigits = s => s.replace(/\d/g, d => SUBSCRIPT[d]);

/** Known molecules by Hill formula → conventional formula and name. */
const KNOWN = {
  H2: ['H2', 'hydrogen'], N2: ['N2', 'nitrogen'], O2: ['O2', 'oxygen'], F2: ['F2', 'fluorine'], Cl2: ['Cl2', 'chlorine'],
  FH: ['HF', 'hydrogen fluoride'], ClH: ['HCl', 'hydrogen chloride'], ClF: ['ClF', 'chlorine monofluoride'],
  H2O: ['H2O', 'water'], H2O2: ['H2O2', 'hydrogen peroxide'], H3N: ['NH3', 'ammonia'], H4N2: ['N2H4', 'hydrazine'],
  F2O: ['OF2', 'oxygen difluoride'], Cl2O: ['Cl2O', 'dichlorine monoxide'], F3N: ['NF3', 'nitrogen trifluoride'],
  ClHO: ['HOCl', 'hypochlorous acid'], FHO: ['HOF', 'hypofluorous acid'], H2N2: ['N2H2', 'diazene'],
  CH4: ['CH4', 'methane'], C2H6: ['C2H6', 'ethane'], C2H4: ['C2H4', 'ethene (ethylene)'], C2H2: ['C2H2', 'ethyne (acetylene)'],
  C3H8: ['C3H8', 'propane'], CO2: ['CO2', 'carbon dioxide'], CHN: ['HCN', 'hydrogen cyanide'],
  CH2O: ['CH2O', 'methanal (formaldehyde)'], CH4O: ['CH3OH', 'methanol'], C2H6O: ['C2H6O', 'ethanol or dimethyl ether'],
  CH3Cl: ['CH3Cl', 'chloromethane'], CH3F: ['CH3F', 'fluoromethane'], CH2Cl2: ['CH2Cl2', 'dichloromethane'],
  CHCl3: ['CHCl3', 'chloroform'], CCl4: ['CCl4', 'carbon tetrachloride'], CF4: ['CF4', 'tetrafluoromethane'],
  CH5N: ['CH3NH2', 'methylamine'], CH2O2: ['HCOOH', 'formic acid'],
};

/** Hill-system formula: C first, H second, rest alphabetical; without C everything alphabetical. */
export function hillFormula(symbols) {
  const counts = {};
  for (const s of symbols) counts[s] = (counts[s] ?? 0) + 1;
  const keys = Object.keys(counts).sort();
  const ordered = counts.C ? ['C', ...(counts.H ? ['H'] : []), ...keys.filter(s => s !== 'C' && s !== 'H')] : keys;
  return ordered.map(s => s + (counts[s] > 1 ? counts[s] : '')).join('');
}

export function describeFormula(symbols) {
  const hill = hillFormula(symbols);
  const known = KNOWN[hill];
  return { formula: subscriptDigits(known ? known[0] : hill), name: known ? known[1] : null, hill };
}
