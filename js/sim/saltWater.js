/**
 * Molecular dynamics of a small crystal in water. DOM-free; runs in a Web Worker. Nothing here knows
 * about dissolving or hydration: δ− oxygen is drawn to cations, δ+ hydrogen to anions, and heat
 * shakes the ions loose.
 *
 * Energy: Coulomb between all charges (no cut-off) + Lennard-Jones between O atoms and ions; soft
 * chamber walls. Same integrator as rigidBodies.js (Langevin BAOAB, exact rotations about the body
 * axes), but on flat arrays: about 150 molecules instead of 16.
 *
 * Units: Å, amu, kJ/mol, time 100 fs internally; public times in fs, temperatures in K.
 * Sites: O, H, H of every water molecule, then the ions.
 */
import { IONS, WATER } from '../data/salts.js';
import { GAS_CONSTANT } from './simulation.js';
import { orthonormalize, randomRotation } from './rigidBodies.js';

const FS = 0.01;
export const STEP = 4;         // fs
const COULOMB = 1389.35;       // kJ·Å/(mol·e²)
const FRICTION = 0.05;         // per 100 fs
const WALL_K = 60;             // kJ/mol/Å²
const WALL_MARGIN = 1.2;       // Å between an O atom or ion and the chamber wall
const VOLUME = 30;             // Å³ per water molecule
const CLEARANCE = 3.1;         // Å between a crystal ion and the O atoms placed around it

const DEG = Math.PI / 180;
const MASS = WATER.massO + 2 * WATER.massH;
/** Body frame: centre of mass at 0, H atoms towards +z in the xz plane; axes = principal axes. */
const Z_H = WATER.bondLength * Math.cos((WATER.angle / 2) * DEG), X_H = WATER.bondLength * Math.sin((WATER.angle / 2) * DEG);
const Z_COM = (2 * WATER.massH * Z_H) / MASS;
export const WATER_SITES = [[0, 0, -Z_COM], [X_H, 0, Z_H - Z_COM], [-X_H, 0, Z_H - Z_COM]];
const SITE_MASS = [WATER.massO, WATER.massH, WATER.massH];
const INERTIA = [0, 1, 2].map(k => WATER_SITES.reduce((s, p, i) => s + SITE_MASS[i] * (p[(k + 1) % 3] ** 2 + p[(k + 2) % 3] ** 2), 0));

export class SaltWaterSimulation {
  temperature = 300;
  friction = FRICTION;
  time = 0;
  /** While true the crystal stays as it is and only the water moves. */
  crystalHeld = false;
  #spare = null;

  /**
   * @param salt         entry of SALTS
   * @param halfExtents  chamber; filled with water at normal density
   */
  constructor(salt, halfExtents, random = Math.random) {
    Object.assign(this, { salt, halfExtents, random });
    this.ions = salt.ions.map(i => IONS[i.id]);
    const n = (this.ionCount = this.ions.length);
    const places = this.#waterPlaces();
    const w = (this.waterCount = places.length);
    this.centre = Float64Array.from(places.flat());
    this.rotation = Array.from({ length: w }, () => randomRotation(random));
    this.velocity = new Float64Array(3 * w);
    this.spin = new Float64Array(3 * w);
    this.ionPosition = Float64Array.from(salt.ions.flatMap(i => i.position));
    this.ionVelocity = new Float64Array(3 * n);
    /** Positions of all sites (O, H, H, … then ions) and the forces on them. */
    this.sites = new Float64Array(9 * w + 3 * n);
    this.forces = new Float64Array(9 * w + 3 * n);

    const mix = (a, b) => [(a.sigma + b.sigma) / 2, Math.sqrt(a.epsilon * b.epsilon)];
    const lj = ([s, e]) => [4 * e * s ** 12, 4 * e * s ** 6];
    this.ljWater = lj(mix(WATER, WATER));
    this.ljIonWater = this.ions.map(i => lj(mix(i, WATER)));
    this.ljIons = this.ions.map(a => this.ions.map(b => lj(mix(a, b))));
    this.#placeSites();
  }

  /** As many O positions as the free volume holds, evenly spread on a staggered grid outside the crystal. */
  #waterPlaces() {
    const inner = this.halfExtents.map(h => h - WALL_MARGIN);
    const crystal = this.salt.ions.map(i => i.position);
    const a = Math.cbrt(2 * VOLUME); // body-centred cubic: two places per cube
    const places = [];
    for (const shift of [0, 0.5]) {
      const counts = inner.map(h => Math.max(1, Math.round((2 * h) / a)));
      for (let i = 0; i < counts[0]; i++) for (let j = 0; j < counts[1]; j++) for (let k = 0; k < counts[2]; k++) {
        const p = [i, j, k].map((c, d) => -inner[d] + ((c + 0.25 + shift) * 2 * inner[d]) / counts[d]);
        if (crystal.every(q => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) > CLEARANCE)) places.push(p);
      }
    }
    return places;
  }

  /** Lets the water settle around the fixed crystal. */
  settle(fs = 4000) {
    this.crystalHeld = true;
    // The first steps start from overlapping molecules: limit the forces and damp strongly.
    const { friction } = this;
    this.friction = 1;
    this.advance(200, { step: 1, limit: 400 });
    this.advance(fs / 2);
    this.friction = friction;
    this.advance(fs / 2);
    this.crystalHeld = false;
    this.ionVelocity.fill(0);
    this.time = 0;
  }

  advance(fs, { step = STEP, limit = Infinity } = {}) {
    const steps = Math.max(1, Math.round(fs / step));
    const dt = step * FS;
    this.evaluate(limit);
    for (let k = 0; k < steps; k++) {
      this.#kick(dt / 2);
      this.#drift(dt / 2);
      this.#thermostat(dt);
      this.#drift(dt / 2);
      this.#placeSites();
      this.evaluate(limit);
      this.#kick(dt / 2);
    }
    for (const R of this.rotation) orthonormalize(R);
    this.time += steps * step;
  }

  #placeSites() {
    const { sites, centre, rotation, waterCount: w } = this;
    for (let m = 0; m < w; m++) {
      const R = rotation[m];
      for (let s = 0; s < 3; s++) {
        const p = WATER_SITES[s], o = 9 * m + 3 * s;
        for (let k = 0; k < 3; k++) sites[o + k] = centre[3 * m + k] + R[3 * k] * p[0] + R[3 * k + 2] * p[2]; // p[1] = 0
      }
    }
    sites.set(this.ionPosition, 9 * w);
  }

  /** Fills `forces` for the current `sites`; returns the potential energy. */
  evaluate(limit = Infinity) {
    const { sites: x, forces: f, waterCount: w, ionCount: n, ions, ljIonWater, ljIons } = this;
    const [A, B] = this.ljWater;
    const qH = WATER.chargeH, qO = -2 * qH;
    const OO = COULOMB * qO * qO, OH = COULOMB * qO * qH, HH = COULOMB * qH * qH;
    const firstIon = 9 * w;
    f.fill(0);
    let energy = 0;
    // O–O pairs feel Lennard-Jones forces too; all other pairs of water sites only their charges.
    for (let p = 0; p < firstIon; p += 3) {
      const px = x[p], py = x[p + 1], pz = x[p + 2], isO = p % 9 === 0;
      const toO = isO ? OO : OH, toH = isO ? OH : HH;
      let fx = 0, fy = 0, fz = 0;
      for (let q = p - (p % 9) + 9; q < firstIon; q += 9) {
        let dx = px - x[q], dy = py - x[q + 1], dz = pz - x[q + 2];
        let r2 = 1 / (dx * dx + dy * dy + dz * dz), v = toO * Math.sqrt(r2), s = v * r2;
        energy += v;
        if (isO) {
          const r6 = r2 * r2 * r2;
          energy += (A * r6 - B) * r6;
          s += (12 * A * r6 - 6 * B) * r6 * r2;
        }
        dx *= s; dy *= s; dz *= s;
        fx += dx; fy += dy; fz += dz;
        f[q] -= dx; f[q + 1] -= dy; f[q + 2] -= dz;

        dx = px - x[q + 3]; dy = py - x[q + 4]; dz = pz - x[q + 5];
        r2 = 1 / (dx * dx + dy * dy + dz * dz); v = toH * Math.sqrt(r2); s = v * r2;
        energy += v;
        dx *= s; dy *= s; dz *= s;
        fx += dx; fy += dy; fz += dz;
        f[q + 3] -= dx; f[q + 4] -= dy; f[q + 5] -= dz;

        dx = px - x[q + 6]; dy = py - x[q + 7]; dz = pz - x[q + 8];
        r2 = 1 / (dx * dx + dy * dy + dz * dz); v = toH * Math.sqrt(r2); s = v * r2;
        energy += v;
        dx *= s; dy *= s; dz *= s;
        fx += dx; fy += dy; fz += dz;
        f[q + 6] -= dx; f[q + 7] -= dy; f[q + 8] -= dz;
      }
      f[p] += fx; f[p + 1] += fy; f[p + 2] += fz;
    }
    for (let j = 0; j < n; j++) {
      const p = firstIon + 3 * j, px = x[p], py = x[p + 1], pz = x[p + 2], charge = ions[j].charge * COULOMB;
      const [a, b] = ljIonWater[j];
      let fx = 0, fy = 0, fz = 0;
      for (let q = 0, onO = true; q < firstIon; q += 3, onO = q % 9 === 0) {
        const dx = px - x[q], dy = py - x[q + 1], dz = pz - x[q + 2];
        const r2 = 1 / (dx * dx + dy * dy + dz * dz), v = charge * (onO ? qO : qH) * Math.sqrt(r2);
        energy += v;
        let s = v * r2;
        if (onO) {
          const r6 = r2 * r2 * r2;
          energy += (a * r6 - b) * r6;
          s += (12 * a * r6 - 6 * b) * r6 * r2;
        }
        fx += dx * s; fy += dy * s; fz += dz * s;
        f[q] -= dx * s; f[q + 1] -= dy * s; f[q + 2] -= dz * s;
      }
      for (let k = j + 1; k < n; k++) {
        const q = firstIon + 3 * k, [c, d] = ljIons[j][k];
        const dx = px - x[q], dy = py - x[q + 1], dz = pz - x[q + 2];
        const r2 = 1 / (dx * dx + dy * dy + dz * dz), r6 = r2 * r2 * r2;
        const v = charge * ions[k].charge * this.salt.attraction * Math.sqrt(r2);
        energy += v + (c * r6 - d) * r6;
        const s = v * r2 + (12 * c * r6 - 6 * d) * r6 * r2;
        fx += dx * s; fy += dy * s; fz += dz * s;
        f[q] -= dx * s; f[q + 1] -= dy * s; f[q + 2] -= dz * s;
      }
      f[p] += fx; f[p + 1] += fy; f[p + 2] += fz;
    }
    const wall = p => {
      for (let k = 0; k < 3; k++) {
        const over = Math.abs(x[p + k]) - (this.halfExtents[k] - WALL_MARGIN);
        if (over <= 0) continue;
        energy += 0.5 * WALL_K * over * over;
        f[p + k] -= Math.sign(x[p + k]) * WALL_K * over;
      }
    };
    for (let p = 0; p < firstIon; p += 9) wall(p);
    for (let p = firstIon; p < f.length; p += 3) wall(p);
    if (limit < Infinity) for (let k = 0; k < f.length; k++) f[k] = Math.max(-limit, Math.min(limit, f[k]));
    return (this.potential = energy);
  }

  #kick(dt) {
    const { forces: f, sites: x, centre: c, velocity: v, spin: L, rotation, waterCount: w } = this;
    for (let m = 0; m < w; m++) {
      let tx = 0, ty = 0, tz = 0;
      const cx = c[3 * m], cy = c[3 * m + 1], cz = c[3 * m + 2];
      for (let p = 9 * m; p < 9 * m + 9; p += 3) {
        const fx = f[p], fy = f[p + 1], fz = f[p + 2];
        v[3 * m] += (dt * fx) / MASS; v[3 * m + 1] += (dt * fy) / MASS; v[3 * m + 2] += (dt * fz) / MASS;
        const rx = x[p] - cx, ry = x[p + 1] - cy, rz = x[p + 2] - cz;
        tx += ry * fz - rz * fy; ty += rz * fx - rx * fz; tz += rx * fy - ry * fx;
      }
      const R = rotation[m];
      for (let k = 0; k < 3; k++) L[3 * m + k] += dt * (R[k] * tx + R[3 + k] * ty + R[6 + k] * tz);
    }
    if (this.crystalHeld) return;
    for (let j = 0; j < this.ionCount; j++)
      for (let k = 0; k < 3; k++) this.ionVelocity[3 * j + k] += (dt * f[9 * w + 3 * j + k]) / this.ions[j].mass;
  }

  #drift(dt) {
    const { centre: c, velocity: v, waterCount: w } = this;
    for (let k = 0; k < 3 * w; k++) c[k] += dt * v[k];
    for (let m = 0; m < w; m++) {
      this.#turn(m, 0, dt / 2); this.#turn(m, 1, dt / 2); this.#turn(m, 2, dt); this.#turn(m, 1, dt / 2); this.#turn(m, 0, dt / 2);
    }
    if (!this.crystalHeld) for (let k = 0; k < this.ionPosition.length; k++) this.ionPosition[k] += dt * this.ionVelocity[k];
  }

  /** Free rotation of molecule m about its own axis k for a time h. */
  #turn(m, k, h) {
    const R = this.rotation[m], L = this.spin, i = (k + 1) % 3, j = (k + 2) % 3;
    const angle = (h * L[3 * m + k]) / INERTIA[k], c = Math.cos(angle), s = Math.sin(angle);
    for (let r = 0; r < 9; r += 3) {
      const a = R[r + i], b = R[r + j];
      R[r + i] = c * a + s * b;
      R[r + j] = c * b - s * a;
    }
    const a = L[3 * m + i], b = L[3 * m + j];
    L[3 * m + i] = c * a + s * b;
    L[3 * m + j] = c * b - s * a;
  }

  #thermostat(dt) {
    if (this.friction === 0) return;
    const keep = Math.exp(-this.friction * dt), noise = Math.sqrt((1 - keep * keep) * GAS_CONSTANT * this.temperature);
    const { velocity: v, spin: L, waterCount: w } = this;
    for (let m = 0; m < w; m++) for (let k = 0; k < 3; k++) {
      v[3 * m + k] = keep * v[3 * m + k] + (noise / Math.sqrt(MASS)) * this.#gauss();
      L[3 * m + k] = keep * L[3 * m + k] + noise * Math.sqrt(INERTIA[k]) * this.#gauss();
    }
    if (this.crystalHeld) return;
    for (let j = 0; j < this.ionCount; j++) for (let k = 0; k < 3; k++)
      this.ionVelocity[3 * j + k] = keep * this.ionVelocity[3 * j + k] + (noise / Math.sqrt(this.ions[j].mass)) * this.#gauss();
  }

  #gauss() {
    if (this.#spare !== null) {
      const v = this.#spare;
      this.#spare = null;
      return v;
    }
    const r = Math.sqrt(-2 * Math.log(1 - this.random())), a = 2 * Math.PI * this.random();
    this.#spare = r * Math.sin(a);
    return r * Math.cos(a);
  }

  kineticEnergy() {
    let sum = 0;
    for (let k = 0; k < this.velocity.length; k++) sum += 0.5 * MASS * this.velocity[k] ** 2 + (0.5 * this.spin[k] ** 2) / INERTIA[k % 3];
    for (let k = 0; k < this.ionVelocity.length; k++) sum += 0.5 * this.ions[Math.floor(k / 3)].mass * this.ionVelocity[k] ** 2;
    return sum;
  }

  kineticTemperature() {
    return (2 * this.kineticEnergy()) / ((6 * this.waterCount + 3 * this.ionCount) * GAS_CONSTANT);
  }
}
