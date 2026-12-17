import { Emitter } from '../core/events.js';
import { Simulation } from '../sim/simulation.js';
import { bondSwitch } from '../sim/forcefield.js';
import { LiveOrbitals } from '../chem/liveOrbitals.js';

const READOUT_INTERVAL = 0.1; // s between 'tick' events
const RELEASE_KICK = 10;      // K

/**
 * Runs the molecular dynamics once the Start animation has finished and keeps the model, the
 * orbitals and the bond labels in step with it.
 *
 * Events: 'state' — active / paused / held twist changed; 'bonds' ({ bond, broken }[]) — bonds broke
 *         or re-formed; 'tick' — new readings, about 10 times a second while something moves
 */
export class Motion extends Emitter {
  sim = null;
  paused = false;
  held = null;        // twist group the student is holding, or null
  temperature = 0;    // K
  speed = 50;         // fs of simulated time per second
  tumble = false;
  #sinceTick = 0;

  constructor({ sceneCtx, model, session, sequence, orbitals, bondPreview }) {
    super();
    Object.assign(this, { model, session, sequence, orbitals, bondPreview });
    sequence.on('finished', () => this.#begin());
    sequence.on('started', () => this.#end());
    session.on('analysis', () => this.#end());
    sceneCtx.onFrame(dt => this.#frame(dt));
  }

  get active() { return this.sim !== null; }

  setTemperature(kelvin) {
    this.temperature = kelvin;
    if (this.sim) this.sim.temperature = kelvin;
  }

  setTumble(on) {
    this.tumble = on;
    if (this.sim) this.sim.tumble = on;
  }

  setPaused(paused) {
    this.paused = paused;
    this.emit('state');
  }

  /** Whole molecule again, at rest in its target geometry. */
  restore() {
    if (!this.active) return;
    this.#begin();
  }

  /** Holds the molecule twisted by `angle` (radians) about a twist group's axis. */
  holdTwist(group, angle) {
    if (!this.sim?.canTwist(group)) return;
    const changed = this.held !== group;
    this.held = group;
    this.sim.setTwist(group, angle);
    this.#show();
    if (changed) this.emit('state');
    this.emit('tick');
  }

  releaseTwist() {
    if (!this.held) return;
    this.held = null;
    this.sim.nudge(RELEASE_KICK); // so it cannot stay balanced exactly on top of the barrier
    this.paused = false;
    this.emit('state');
  }

  /** The weakest intact bond (from the analysis), or null. */
  weakestBond() {
    const intact = this.session.analysis.bonds.filter((b, k) => !this.sim.broken[k] && b.energy);
    return intact.sort((p, q) => p.energy - q.energy)[0] ?? null;
  }

  #begin() {
    const { analysis, geometry } = this.session;
    const atoms = this.model.atoms.map(a => ({ id: a.id, symbol: a.symbol, position: geometry.positions.get(a.id) }));
    this.sim = new Simulation(atoms, analysis, this.model.halfExtents);
    this.sim.temperature = this.temperature;
    this.sim.tumble = this.tumble;
    this.live = new LiveOrbitals(this.sequence.orbitals);
    this.bondIndex = new Map(analysis.bonds.flatMap((b, k) => [[`${b.a}|${b.b}`, k], [`${b.b}|${b.a}`, k]]));
    this.held = null;
    this.paused = false;
    this.#show();
    this.bondPreview.setBroken(this.isBroken);
    this.emit('state');
    this.emit('tick');
  }

  #end() {
    if (!this.sim) return;
    this.sim = null;
    this.held = null;
    this.emit('state');
  }

  isBroken = (a, b) => this.sim.broken[this.bondIndex.get(`${a}|${b}`)];
  #strength = (a, b) => {
    const k = this.bondIndex.get(`${a}|${b}`);
    const { r, r0 } = this.sim.field.bonds[k];
    return this.sim.broken[k] ? 0 : bondSwitch(r - r0)[0];
  };

  #frame(dt) {
    if (!this.sim || this.paused || this.held || this.sim.atRest()) return;
    const changes = this.sim.advance(this.speed * dt);
    this.#show();
    if (changes.length) {
      this.bondPreview.setBroken(this.isBroken);
      this.emit('bonds', changes);
    }
    this.#sinceTick += dt;
    if (this.#sinceTick >= READOUT_INTERVAL || changes.length) {
      this.#sinceTick = 0;
      this.emit('tick');
    }
  }

  /** Puts the simulated positions on screen. */
  #show() {
    const positions = this.sim.positions();
    this.model.setPositions(positions);
    this.live.update(positions, this.isBroken);
    this.orbitals.updateLive(this.live, positions, { isBroken: this.isBroken, strength: this.#strength });
  }
}
