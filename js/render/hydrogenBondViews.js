import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { createOrbitalMaterial, fillGeometry } from './orbitalSurfaces.js';
import { BOUNDARY, sp3Orbital, hydrogenOrbital } from './moleculeViews.js';

export const HYDROGEN_BOND_COLOR = '#22d3ee';
const DASHES = 5;
const DASH_RADIUS = 0.055;     // Å
const DASH_SHARE = 0.55;       // dash length / (dash + gap)
const FADE_TIME = 0.25;        // s
/** H···Y distance the overlap volume is built for (the bond's best length), by acceptor. */
const REFERENCE_LENGTH = { O: 1.75, N: 1.95 };
/** The volume is the part of the drawn lone pair inside the surface holding this share of H's 1s density. */
const H_ENCLOSED = 0.6;
/** Stretch (Å beyond REFERENCE_LENGTH) over which the overlap fades away. */
const OVERLAP_RANGE = 0.7;
const Z = new THREE.Vector3(0, 0, 1);

/**
 * Draws hydrogen bonds: a dashed line from the H atom to the N or O atom, the region where the lone
 * pair overlaps with the H atom's orbital, and the length. Bonds fade in and out.
 */
export class HydrogenBondViews {
  #views = new Map();     // bond key → { group, bond, fade, alive, … }
  #overlaps = new Map();  // acceptor element → BufferGeometry, lone pair along +z

  /** @param getBonds  () → current bonds of a HydrogenBonds tracker */
  constructor({ sceneCtx, settings, workers, shared, getBonds }) {
    Object.assign(this, { settings, workers, shared, getBonds });
    this.group = new THREE.Group();
    this.group.name = 'hydrogen-bonds';
    sceneCtx.scene.add(this.group);
    this.dash = new THREE.CylinderGeometry(DASH_RADIUS, DASH_RADIUS, 1, 10).rotateX(Math.PI / 2);
    sceneCtx.onFrame(dt => this.#frame(dt));
  }

  /** Removes everything at once (chamber cleared). */
  clear() {
    for (const key of [...this.#views.keys()]) this.#remove(key);
  }

  #overlap(symbol) {
    let geometry = this.#overlaps.get(symbol);
    if (!geometry) {
      geometry = new THREE.BufferGeometry();
      this.#overlaps.set(symbol, geometry);
      this.workers.run('intersection', [sp3Orbital(symbol), [0, 0, 0], BOUNDARY, hydrogenOrbital(), [0, 0, REFERENCE_LENGTH[symbol]], H_ENCLOSED])
        .then(r => r && fillGeometry(geometry, r)).catch(error => console.error('overlap mesh failed', error));
    }
    return geometry;
  }

  #create(bond) {
    const symbol = bond.type.at(-1);
    const fade = { value: 0 };
    const group = new THREE.Group();
    const material = new THREE.MeshBasicMaterial({ color: HYDROGEN_BOND_COLOR, transparent: true });
    const dashes = Array.from({ length: DASHES }, () => new THREE.Mesh(this.dash, material));
    const overlap = new THREE.Mesh(this.#overlap(symbol), createOrbitalMaterial(this.shared,
      { color: HYDROGEN_BOND_COLOR, alpha: 1, baseAlpha: 0.3, rimAlpha: 0.6, fade }));
    overlap.frustumCulled = false;
    overlap.renderOrder = 2;
    const el = document.createElement('div');
    el.className = 'bond-label';
    el.style.color = HYDROGEN_BOND_COLOR;
    const label = new CSS2DObject(el);
    group.add(...dashes, overlap, label);
    this.group.add(group);
    const view = { group, material, dashes, overlap, label, fade, symbol, bond, alive: true };
    this.#views.set(bond.key, view);
    return view;
  }

  #remove(key) {
    const { group, material, overlap, label } = this.#views.get(key);
    this.group.remove(group);
    material.dispose();
    overlap.material.dispose();
    label.element.remove();
    this.#views.delete(key);
  }

  #frame(dt) {
    for (const v of this.#views.values()) v.alive = false;
    for (const bond of this.getBonds()) {
      const view = this.#views.get(bond.key) ?? this.#create(bond);
      view.alive = true;
      view.bond = bond;
    }
    for (const [key, view] of [...this.#views]) {
      view.fade.value = Math.max(0, Math.min(1, view.fade.value + (view.alive ? dt : -dt) / FADE_TIME));
      if (!view.alive && view.fade.value === 0) this.#remove(key);
      else this.#place(view);
    }
  }

  #place({ group, material, dashes, overlap, label, fade, symbol, bond }) {
    // The group's z axis runs from the acceptor atom to the H atom.
    const start = new THREE.Vector3(...bond.to), along = new THREE.Vector3(...bond.from).sub(start);
    const length = along.length();
    group.position.copy(start);
    group.quaternion.setFromUnitVectors(Z, along.normalize());
    const from = 0.38, to = length - 0.26; // leave the two spheres free
    const pitch = (to - from) / (DASHES - 1 + DASH_SHARE);
    dashes.forEach((d, k) => {
      d.position.z = from + pitch * (k + DASH_SHARE / 2);
      d.scale.z = pitch * DASH_SHARE;
    });
    material.opacity = fade.value;
    const stretch = (length - REFERENCE_LENGTH[symbol]) / OVERLAP_RANGE;
    overlap.material.uniforms.uAlpha.value = 1 - Math.max(0, Math.min(1, stretch));
    overlap.visible = this.settings.get('showOverlap');
    label.position.z = length / 2;
    label.visible = this.settings.get('showLengths');
    label.element.textContent = `${length.toFixed(2)} Å`;
  }
}
