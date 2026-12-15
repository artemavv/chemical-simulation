import { Emitter } from './events.js';
import { analyze } from '../chem/bonding.js';
import { buildGeometry, fitInside } from '../chem/geometry.js';
import { radiusAngstrom } from '../data/elements.js';

/**
 * Result of the last Start: bond analysis, target geometry (fitted into the chamber) and the
 * student's placement it started from. Cleared whenever the student edits the chamber.
 * Emits 'analysis' with the result or null.
 */
export class Session extends Emitter {
  analysis = null;
  geometry = null;
  startPositions = null; // Map id → position at the moment Start was pressed

  constructor(model) {
    super();
    this.model = model;
    model.on('changed', () => this.clear());
  }

  run() {
    const atoms = this.model.atoms;
    this.startPositions = new Map(atoms.map(a => [a.id, [...a.position]]));
    this.analysis = analyze(atoms);
    this.geometry = buildGeometry(this.analysis, atoms);
    const symbol = new Map(atoms.map(a => [a.id, a.symbol]));
    fitInside(this.geometry.positions, this.analysis.molecules, this.model.halfExtents, id => radiusAngstrom(symbol.get(id)));
    this.emit('analysis', this.analysis);
    return this.analysis;
  }

  clear() {
    if (!this.analysis) return;
    this.analysis = null;
    this.geometry = null;
    this.startPositions = null;
    this.emit('analysis', null);
  }
}
