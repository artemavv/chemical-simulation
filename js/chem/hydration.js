/**
 * Reads the state of a dissolving crystal from the positions: which ions still touch counter-ions,
 * and which water molecules surround each ion. DOM-free.
 */
import { IONS } from '../data/salts.js';

/**
 * @param salt       entry of SALTS
 * @param sites      flat positions: O, H, H of every water molecule, then the ions
 * @param waterCount number of water molecules
 * @returns {{ ions: { id, state: 'crystal' | 'pair' | 'free', water: number, distance: number | null }[],
 *             crystal: number, pair: number, free: number, hydration: Record<string, number> }}
 *   state: 'free' = touches no counter-ion, 'pair' = only one cation and one anion together, 'crystal' = a larger group;
 *   water / distance: molecules in the first shell and their mean ion–O distance;
 *   hydration: mean `water` per kind of ion.
 */
export function analyseSolution(salt, sites, waterCount) {
  const first = 9 * waterCount, n = salt.ions.length;
  const between = (p, q) => Math.hypot(sites[p] - sites[q], sites[p + 1] - sites[q + 1], sites[p + 2] - sites[q + 2]);
  const charge = salt.ions.map(i => IONS[i.id].charge);

  const group = salt.ions.map((_, j) => j);
  const root = j => { while (group[j] !== j) j = group[j]; return j; };
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++)
    if (charge[i] * charge[j] < 0 && between(first + 3 * i, first + 3 * j) < salt.contact) group[root(i)] = root(j);
  const size = new Array(n).fill(0);
  for (let j = 0; j < n; j++) size[root(j)]++;

  const counts = { crystal: 0, pair: 0, free: 0 };
  const sums = {};
  const ions = salt.ions.map(({ id }, j) => {
    let water = 0, total = 0;
    for (let m = 0; m < waterCount; m++) {
      const d = between(9 * m, first + 3 * j);
      if (d > IONS[id].shell) continue;
      water++;
      total += d;
    }
    const s = size[root(j)], state = s === 1 ? 'free' : s === 2 ? 'pair' : 'crystal';
    counts[state]++;
    const sum = (sums[id] ??= { n: 0, water: 0 });
    sum.n++;
    sum.water += water;
    return { id, state, water, distance: water ? total / water : null };
  });
  return { ions, ...counts, hydration: Object.fromEntries(Object.entries(sums).map(([id, s]) => [id, s.water / s.n])) };
}

/** Water in the first shell of ion `only` (an index), or of any ion if null: 1 or 0 per molecule. */
export function shellOf(salt, sites, waterCount, only = null) {
  const shell = new Uint8Array(waterCount);
  salt.ions.forEach(({ id }, j) => {
    if (only !== null && j !== only) return;
    const p = 9 * waterCount + 3 * j, limit = IONS[id].shell ** 2;
    for (let m = 0; m < waterCount; m++) {
      const q = 9 * m;
      if ((sites[q] - sites[p]) ** 2 + (sites[q + 1] - sites[p + 1]) ** 2 + (sites[q + 2] - sites[p + 2]) ** 2 <= limit) shell[m] = 1;
    }
  });
  return shell;
}
