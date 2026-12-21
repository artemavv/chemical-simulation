import { Emitter } from '../core/events.js';
import { RigidSimulation } from '../sim/rigidBodies.js';
import { HydrogenBonds } from '../chem/hydrogenBonds.js';

const READOUT_INTERVAL = 0.2;  // s between 'tick' events
const AVERAGE_OVER = 5000;     // fs

/**
 * Runs the simulation of the hydrogen-bond mode and keeps track of the bonds. Molecules may be
 * added, dragged and removed while it runs.
 *
 * Events: 'state' — started / paused / temperature changed; 'bonds' ({ formed, broken }) — hydrogen
 *         bonds changed; 'tick' — new readings
 */
export class MoleculeMotion extends Emitter {
  started = false;
  paused = false;
  speed = 160;            // fs of simulated time per second
  hydrogenBonds = new HydrogenBonds();
  #sinceTick = 0;
  #history = [];          // [time, bond count]

  constructor({ sceneCtx, model, temperature }) {
    super();
    this.model = model;
    this.sim = new RigidSimulation(() => model.molecules, model.halfExtents);
    this.sim.temperature = temperature;
    model.on('changed', () => {
      if (model.count === 0) this.stop();
      this.#history = [];
      this.#detect();
      this.emit('tick');
    });
    sceneCtx.onFrame(dt => this.#frame(dt));
  }

  get running() { return this.started && !this.paused; }
  get temperature() { return this.sim.temperature; }
  get bonds() { return this.hydrogenBonds.bonds; }

  setTemperature(kelvin) {
    this.sim.temperature = kelvin;
    this.#history = [];
    this.emit('state');
  }

  /** Start, or pause / resume once started. */
  toggle() {
    if (!this.started && this.model.count === 0) return;
    if (this.started) this.paused = !this.paused;
    else this.started = true;
    this.#detect();
    this.emit('state');
  }

  /** Back to the state before Start. */
  stop() {
    this.started = this.paused = false;
    this.sim.time = 0;
    this.#history = [];
    this.#detect();
    this.emit('state');
  }

  /** The molecule the student is dragging (null = none); its centre does not move by itself. */
  setHeld(id) { this.sim.heldId = id; }

  /** Number of hydrogen bonds averaged over the last picoseconds, or null when there is no history yet. */
  averageBonds() {
    return this.#history.length < 5 ? null : this.#history.reduce((s, [, n]) => s + n, 0) / this.#history.length;
  }

  /** Looks for hydrogen bonds at the current positions (none before Start). */
  #detect() {
    const changes = this.hydrogenBonds.update(this.started ? this.model.molecules : [], this.sim.time);
    if (changes.formed.length || changes.broken.length) this.emit('bonds', changes);
  }

  #frame(dt) {
    if (!this.started) return;
    if (!this.paused && (this.sim.heldId !== null || !this.sim.atRest())) {
      this.sim.advance(this.speed * dt);
      this.model.emit('moved');
    }
    this.#detect(); // also when paused: the student may be dragging or turning a molecule
    this.#sinceTick += dt;
    if (this.#sinceTick < READOUT_INTERVAL) return;
    this.#sinceTick = 0;
    if (!this.paused) {
      this.#history.push([this.sim.time, this.bonds.length]);
      while (this.#history[0][0] < this.sim.time - AVERAGE_OVER) this.#history.shift();
    }
    this.emit('tick');
  }
}
