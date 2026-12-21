import { Emitter } from './events.js';

export const DISPLAY_DEFAULTS = {
  sizeMode: 'nucleus',      // 'covalent' | 'nucleus'
  showOrbitals: true,
  showS: true,
  showP: true,
  showCore: false,          // inner-shell electrons
  showEmpty: true,          // unoccupied orbitals as faint ghosts
  bondsOnly: true,          // after Start: hide all orbitals, show only the σ / π bond overlap volumes
  colorMode: 'type',        // 'type' | 'phase'
  enclosed: 0.9,            // share of electron probability inside each drawn boundary surface
  opacity: 1,
};

/** Display options shared by renderers and the panel. Emits 'changed' with { key, value }. */
export class DisplaySettings extends Emitter {
  #values;

  constructor(initial = {}) {
    super();
    this.#values = { ...DISPLAY_DEFAULTS, ...initial };
  }

  get(key) {
    if (!(key in this.#values)) throw new Error(`Unknown display setting: ${key}`);
    return this.#values[key];
  }

  set(key, value) {
    if (!(key in this.#values)) throw new Error(`Unknown display setting: ${key}`);
    if (this.#values[key] === value) return;
    this.#values[key] = value;
    this.emit('changed', { key, value });
  }
}
