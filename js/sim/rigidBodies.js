/**
 * Molecular dynamics of rigid molecules (water, ammonia) and ions (Na⁺, Ca²⁺) that attract each other through their
 * partial charges. DOM-free. Nothing here knows about hydrogen bonds: they form by themselves,
 * because the positive H atoms are drawn to the negative lone pairs of other molecules.
 *
 * O–H and N–H bonds are kept rigid: at the temperatures of this demo they never break, and without
 * their very fast vibrations the simulation can cover many picoseconds.
 *
 * Energy between two molecules: Coulomb between charge sites + Lennard-Jones between heavy atoms.
 * Integrator: Langevin BAOAB; rotations by the symplectic splitting of Dullweber, Leimkuhler and
 * McLachlan (exact rotations about the body axes), which conserves energy well at 1 fs steps.
 *
 * Units: Å, amu, kJ/mol, time 100 fs internally; public times in fs, temperatures in K.
 *
 * Body: { id, species, position: centre of mass, rotation: 9 numbers (row-major, body → world),
 *         velocity, spin: angular momentum in the body frame }
 */
import { getMolecule, PAIR_LJ } from '../data/molecules.js';
import { GAS_CONSTANT } from './simulation.js';

const FS = 0.01;
const MAX_STEP = 1;            // fs
const FRICTION = 0.15;         // per 100 fs
const COULOMB = 1389.35;       // kJ·Å/(mol·e²)
const SOFT_CHARGE = 0.6;       // Å: charges closer than this act like smeared-out ones
const SOFT_CORE = 0.75;        // below this fraction of σ the repulsion continues as a straight line
const WALL_K = 300;            // kJ/mol/Å²
const CENTRE_K = 4;            // kJ/mol/Å²: spring between the common centre of mass and the chamber centre
const WALL_MARGIN = 0.4;       // Å between an atom's centre and the chamber wall

/** World position of a body-frame point. */
export function toWorld({ position: c, rotation: R }, p) {
  return [
    c[0] + R[0] * p[0] + R[1] * p[1] + R[2] * p[2],
    c[1] + R[3] * p[0] + R[4] * p[1] + R[5] * p[2],
    c[2] + R[6] * p[0] + R[7] * p[1] + R[8] * p[2],
  ];
}

/** World direction of a body-frame vector. */
export function turnToWorld({ rotation: R }, p) {
  return [R[0] * p[0] + R[1] * p[1] + R[2] * p[2], R[3] * p[0] + R[4] * p[1] + R[5] * p[2], R[6] * p[0] + R[7] * p[1] + R[8] * p[2]];
}

/** Uniformly distributed random rotation matrix (Shoemake's random quaternion). */
export function randomRotation(random = Math.random) {
  const u = random(), a = 2 * Math.PI * random(), b = 2 * Math.PI * random();
  const s = Math.sqrt(1 - u), t = Math.sqrt(u);
  const [x, y, z, w] = [s * Math.sin(a), s * Math.cos(a), t * Math.sin(b), t * Math.cos(b)];
  return [
    1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
    2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
    2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y),
  ];
}

/** Lennard-Jones energy and −dE/dr / r, continued linearly at very short distances. */
function lennardJones({ sigma, epsilon }, r) {
  const at = Math.max(r, SOFT_CORE * sigma);
  const s6 = (sigma / at) ** 6;
  const slope = (24 * epsilon * (2 * s6 * s6 - s6)) / at; // −dE/dr
  return [4 * epsilon * (s6 * s6 - s6) + slope * (at - r), slope / Math.max(r, 1e-6)];
}

const ljOf = (a, b) => PAIR_LJ[a < b ? `${a}-${b}` : `${b}-${a}`];

export class RigidSimulation {
  temperature = 0;
  time = 0;
  /** Id of a molecule held by the student: its centre stays put, but it may turn. */
  heldId = null;
  friction = FRICTION;
  #gaussSpare = null;

  /**
   * @param {() => object[]} bodies  returns the current bodies (molecules may come and go)
   */
  constructor(bodies, halfExtents, random = Math.random) {
    this.getBodies = bodies;
    this.halfExtents = halfExtents;
    this.random = random;
  }

  advance(fs) {
    const bodies = this.getBodies();
    if (bodies.length === 0) return;
    const steps = Math.max(1, Math.ceil(fs / MAX_STEP));
    const dt = (fs / steps) * FS;
    let forces = this.evaluate(bodies);
    for (let k = 0; k < steps; k++) {
      this.#kick(bodies, forces, dt / 2);
      for (const b of bodies) this.#drift(b, dt / 2);
      this.#thermostat(bodies, dt);
      for (const b of bodies) this.#drift(b, dt / 2);
      forces = this.evaluate(bodies);
      this.#kick(bodies, forces, dt / 2);
    }
    this.potential = forces.energy;
    for (const b of bodies) orthonormalize(b.rotation);
    this.time += fs;
  }

  /** Potential energy and, per body, the force (world) and torque (body frame). */
  evaluate(bodies) {
    const n = bodies.length;
    const species = bodies.map(b => getMolecule(b.species));
    const sites = bodies.map((b, i) => species[i].charges.map(c => toWorld(b, c.position)));
    const heavy = bodies.map((b, i) => toWorld(b, species[i].atoms[0].position));
    const force = bodies.map(() => [0, 0, 0]), torque = bodies.map(() => [0, 0, 0]);
    let energy = 0;
    const loads = bodies.map((b, i) => ({ centre: b.position, force: force[i], torque: torque[i] }));
    for (let i = 0; i < n; i++)
      for (let j = i + 1; j < n; j++)
        energy += pairTerms(species[i], species[j], sites[i], sites[j], heavy[i], heavy[j], loads[i], loads[j]);
    bodies.forEach((b, i) => {
      for (const a of species[i].atoms) {
        const p = toWorld(b, a.position);
        for (let k = 0; k < 3; k++) {
          const over = Math.abs(p[k]) - (this.halfExtents[k] - WALL_MARGIN);
          if (over <= 0) continue;
          energy += 0.5 * WALL_K * over * over;
          const f = [0, 0, 0];
          f[k] = -Math.sign(p[k]) * WALL_K * over;
          apply(loads[i], p, ...f);
        }
      }
    });
    // Keeps the group from drifting into a corner. Every molecule gets the same acceleration, so
    // this does not change how the molecules move relative to each other.
    if (this.heldId === null) {
      const total = species.reduce((s, m) => s + m.mass, 0);
      for (let k = 0; k < 3; k++) {
        const centre = bodies.reduce((s, b, i) => s + species[i].mass * b.position[k], 0) / total;
        energy += 0.5 * CENTRE_K * centre * centre;
        bodies.forEach((_, i) => { force[i][k] -= (CENTRE_K * centre * species[i].mass) / total; });
      }
    }
    bodies.forEach((b, i) => {
      const R = b.rotation, t = torque[i];
      torque[i] = [R[0] * t[0] + R[3] * t[1] + R[6] * t[2], R[1] * t[0] + R[4] * t[1] + R[7] * t[2], R[2] * t[0] + R[5] * t[1] + R[8] * t[2]];
    });
    return { energy, force, torque };
  }

  #kick(bodies, { force, torque }, dt) {
    bodies.forEach((b, i) => {
      const { mass } = getMolecule(b.species);
      for (let k = 0; k < 3; k++) {
        b.velocity[k] += (dt * force[i][k]) / mass;
        b.spin[k] += dt * torque[i][k];
      }
      if (b.id === this.heldId) b.velocity.fill(0);
    });
  }

  #drift(b, dt) {
    const { inertia: I } = getMolecule(b.species);
    for (let k = 0; k < 3; k++) b.position[k] += dt * b.velocity[k];
    if (!I[0]) return; // an ion is a point: nothing to rotate
    const turn = (k, h) => rotateAbout(b, k, (h * b.spin[k]) / I[k]);
    turn(0, dt / 2); turn(1, dt / 2); turn(2, dt); turn(1, dt / 2); turn(0, dt / 2);
  }

  #thermostat(bodies, dt) {
    const keep = Math.exp(-this.friction * dt);
    const noise = Math.sqrt((1 - keep * keep) * GAS_CONSTANT * this.temperature);
    for (const b of bodies) {
      const { mass, inertia } = getMolecule(b.species);
      for (let k = 0; k < 3; k++) {
        b.velocity[k] = keep * b.velocity[k] + (noise ? (noise / Math.sqrt(mass)) * this.#gauss() : 0);
        b.spin[k] = keep * b.spin[k] + (noise ? noise * Math.sqrt(inertia[k]) * this.#gauss() : 0);
      }
      if (b.id === this.heldId) b.velocity.fill(0);
    }
  }

  #gauss() {
    if (this.#gaussSpare !== null) {
      const v = this.#gaussSpare;
      this.#gaussSpare = null;
      return v;
    }
    const r = Math.sqrt(-2 * Math.log(1 - this.random())), a = 2 * Math.PI * this.random();
    this.#gaussSpare = r * Math.sin(a);
    return r * Math.cos(a);
  }

  kineticEnergy() {
    return this.getBodies().reduce((sum, b) => {
      const { mass, inertia } = getMolecule(b.species);
      for (let k = 0; k < 3; k++) sum += 0.5 * mass * b.velocity[k] ** 2 + (inertia[k] ? (0.5 * b.spin[k] ** 2) / inertia[k] : 0);
      return sum;
    }, 0);
  }

  /** Temperature of the current motion (6 degrees of freedom per molecule, 3 per ion; fluctuates strongly). */
  kineticTemperature() {
    const freedom = this.getBodies().reduce((sum, b) => sum + (getMolecule(b.species).isIon ? 3 : 6), 0);
    return freedom ? (2 * this.kineticEnergy()) / (freedom * GAS_CONSTANT) : 0;
  }

  /** At 0 K once everything has settled: nothing left to compute. */
  atRest() {
    if (this.temperature > 0 || this.kineticTemperature() > 0.01) return false;
    const { force, torque } = this.evaluate(this.getBodies());
    return [...force, ...torque].every(f => Math.hypot(...f) < 0.3);
  }
}

/** Interaction energy of two molecules, kJ/mol (negative = attraction). */
export function pairEnergy(a, b) {
  const A = getMolecule(a.species), B = getMolecule(b.species);
  return pairTerms(A, B, A.charges.map(c => toWorld(a, c.position)), B.charges.map(c => toWorld(b, c.position)),
    toWorld(a, A.atoms[0].position), toWorld(b, B.atoms[0].position), null, null);
}

/** Adds force (fx, fy, fz) acting at world point p to a body's load { centre, force, torque }. */
function apply({ centre: c, force: f, torque: t }, p, fx, fy, fz) {
  f[0] += fx; f[1] += fy; f[2] += fz;
  const x = p[0] - c[0], y = p[1] - c[1], z = p[2] - c[2];
  t[0] += y * fz - z * fy; t[1] += z * fx - x * fz; t[2] += x * fy - y * fx;
}

/** Energy of a pair of molecules; adds the forces to their loads (null = energy only). */
function pairTerms(A, B, sitesA, sitesB, heavyA, heavyB, loadA, loadB) {
  let energy = 0;
  for (let p = 0; p < sitesA.length; p++) {
    const a = sitesA[p], qa = A.charges[p].q * COULOMB;
    for (let q = 0; q < sitesB.length; q++) {
      const b = sitesB[q];
      const dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
      const r2 = dx * dx + dy * dy + dz * dz;
      const qq = qa * B.charges[q].q;
      let s; // force on B = s·d
      if (r2 >= SOFT_CHARGE * SOFT_CHARGE) {
        const v = qq / Math.sqrt(r2);
        energy += v;
        s = v / r2;
      } else {
        // Field inside a uniformly charged ball: finite at r → 0, smooth at SOFT_CHARGE.
        energy += (qq * (3 - r2 / SOFT_CHARGE ** 2)) / (2 * SOFT_CHARGE);
        s = qq / SOFT_CHARGE ** 3;
      }
      if (!loadA) continue;
      apply(loadA, a, -dx * s, -dy * s, -dz * s);
      apply(loadB, b, dx * s, dy * s, dz * s);
    }
  }
  const dx = heavyB[0] - heavyA[0], dy = heavyB[1] - heavyA[1], dz = heavyB[2] - heavyA[2];
  const [v, s] = lennardJones(ljOf(A.heavy, B.heavy), Math.hypot(dx, dy, dz));
  if (loadA) {
    apply(loadA, heavyA, -dx * s, -dy * s, -dz * s);
    apply(loadB, heavyB, dx * s, dy * s, dz * s);
  }
  return energy + v;
}

/** Rotates a body by `angle` about its own axis k; its angular momentum stays fixed in space. */
function rotateAbout({ rotation: R, spin: L }, k, angle) {
  const c = Math.cos(angle), s = Math.sin(angle);
  const i = (k + 1) % 3, j = (k + 2) % 3;
  for (let r = 0; r < 9; r += 3) {
    const a = R[r + i], b = R[r + j];
    R[r + i] = c * a + s * b;
    R[r + j] = c * b - s * a;
  }
  const a = L[i], b = L[j];
  L[i] = c * a + s * b;
  L[j] = c * b - s * a;
}

/** Removes the rounding errors that slowly build up in a rotation matrix (Gram–Schmidt). */
export function orthonormalize(R) {
  const unit = r => { const l = Math.hypot(R[r], R[r + 1], R[r + 2]); for (let k = 0; k < 3; k++) R[r + k] /= l; };
  unit(0);
  const d = R[0] * R[3] + R[1] * R[4] + R[2] * R[5];
  for (let k = 0; k < 3; k++) R[3 + k] -= d * R[k];
  unit(3);
  R[6] = R[1] * R[5] - R[2] * R[4];
  R[7] = R[2] * R[3] - R[0] * R[5];
  R[8] = R[0] * R[4] - R[1] * R[3];
}
