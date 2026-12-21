/**
 * Finds hydrogen bonds X–H···Y from the positions of the atoms, with the usual geometric test: the
 * H atom is close to the N or O atom of another molecule, and X–H points at it. DOM-free.
 *
 * A bond is recognized at a short distance and a nearly straight angle, and counts as broken only
 * when it is clearly longer or bent, so it does not flicker while the molecules shake.
 */
import { getMolecule } from '../data/molecules.js';
import { atomPositions } from '../core/moleculeModel.js';
import { pairEnergy } from '../sim/rigidBodies.js';
import { angleDeg, distance, sub } from './vec.js';

export const FORM = { distance: 2.5, angle: 140 };   // H···Y in Å, X–H···Y in degrees
export const BREAK = { distance: 2.9, angle: 115 };

export class HydrogenBonds {
  /** Current bonds: { key, donor, h, acceptor (ids; h = atom index), type, length, angle, energy, from, to, since } */
  bonds = [];

  /**
   * @param {object[]} molecules  bodies from MoleculeModel
   * @param {number} time         simulated time, fs
   * @returns {{ formed: object[], broken: object[] }}
   */
  update(molecules, time = 0) {
    const before = new Map(this.bonds.map(b => [b.key, b]));
    const atoms = molecules.map(atomPositions);
    const candidates = [];
    molecules.forEach((d, i) => {
      for (let h = 1; h < atoms[i].length; h++) {
        molecules.forEach((a, j) => {
          if (i === j) return;
          const from = atoms[i][h], to = atoms[j][0];
          const length = distance(from, to);
          const key = `${d.id}.${h}>${a.id}`;
          const old = before.get(key);
          const limit = old ? BREAK : FORM;
          if (length > limit.distance) return;
          const angle = angleDeg(sub(atoms[i][0], from), sub(to, from));
          if (angle < limit.angle) return;
          candidates.push({
            key, donor: d.id, h, acceptor: a.id, length, angle, from, to, since: old?.since ?? time, old: !!old,
            type: `${getMolecule(d.species).heavy}–H···${getMolecule(a.species).heavy}`, pair: [d, a],
          });
        });
      }
    });
    // Each H atom takes part in one bond and each lone pair accepts one; existing bonds go first.
    candidates.sort((p, q) => q.old - p.old || p.length - q.length);
    const usedH = new Set(), accepted = new Map();
    this.bonds = candidates.filter(b => {
      const hKey = `${b.donor}.${b.h}`, n = accepted.get(b.acceptor) ?? 0;
      if (usedH.has(hKey) || n >= getMolecule(b.pair[1].species).lonePairs.length) return false;
      usedH.add(hKey);
      accepted.set(b.acceptor, n + 1);
      return true;
    }).map(({ old, pair, ...b }) => ({ ...b, energy: pairEnergy(...pair) }));
    const now = new Set(this.bonds.map(b => b.key));
    return {
      formed: this.bonds.filter(b => !before.has(b.key)),
      broken: [...before.values()].filter(b => !now.has(b.key)),
    };
  }

  /** How many bonds a molecule donates its H atoms to and accepts with its lone pairs. */
  countOf(id) {
    return {
      donated: this.bonds.filter(b => b.donor === id).length,
      accepted: this.bonds.filter(b => b.acceptor === id).length,
    };
  }

  /** Averages per bond type, most frequent first: [{ type, count, length, angle, energy }]. */
  summary() {
    const types = new Map();
    for (const b of this.bonds) {
      const t = types.get(b.type) ?? { type: b.type, count: 0, length: 0, angle: 0, energy: 0 };
      t.count++;
      for (const k of ['length', 'angle', 'energy']) t[k] += b[k];
      types.set(b.type, t);
    }
    return [...types.values()].map(t => ({ ...t, length: t.length / t.count, angle: t.angle / t.count, energy: t.energy / t.count }))
      .sort((p, q) => q.count - p.count || p.type.localeCompare(q.type));
  }
}
