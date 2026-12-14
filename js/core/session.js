import { Emitter } from './events.js';
import { analyze } from '../chem/bonding.js';
import { buildGeometry } from '../chem/geometry.js';

/**
 * Result of the last Start: bond analysis + target geometry. Cleared whenever the chamber
 * contents change. Emits 'analysis' with the result or null.
 */
export class Session extends Emitter {
  analysis = null;
  geometry = null;

  constructor(model) {
    super();
    this.model = model;
    model.on('changed', () => this.clear());
  }

  run() {
    const atoms = this.model.atoms;
    this.analysis = analyze(atoms);
    this.geometry = buildGeometry(this.analysis, atoms);
    this.emit('analysis', this.analysis);
    return this.analysis;
  }

  clear() {
    if (!this.analysis) return;
    this.analysis = null;
    this.geometry = null;
    this.emit('analysis', null);
  }
}
