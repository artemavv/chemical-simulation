import * as THREE from 'three';
import { ION_VICINITY, SHELL_RADIUS, oxygensNearIons } from '../chem/hydrogenBonds.js';
import { HEAVY_RADIUS, ION_RADIUS } from './moleculeViews.js';

const COLOR = '#ff7a7a';       // light red: towards a positive charge, readable on the red glow and next to red O atoms
const GAP = 0.08;              // Å left free at both spheres
const MAX_LENGTH = 0.38;       // Å
const HEAD_LENGTH = 0.17, HEAD_RADIUS = 0.09, SHAFT_RADIUS = 0.035;
const Y = new THREE.Vector3(0, 1, 0);

/**
 * Small arrows from O atoms towards a nearby positive ion: the direction in which the ion pulls the
 * δ− side of the molecule. They fade in between ION_VICINITY and SHELL_RADIUS.
 */
export class IonArrowViews {
  #views = new Map();     // "molecule>ion" → { group, material, shaft, head }
  #shaft = new THREE.CylinderGeometry(SHAFT_RADIUS, SHAFT_RADIUS, 1, 10).translate(0, 0.5, 0);
  #head = new THREE.ConeGeometry(HEAD_RADIUS, HEAD_LENGTH, 16).translate(0, HEAD_LENGTH / 2, 0);

  constructor({ sceneCtx, model, settings }) {
    this.model = model;
    settings.on('changed', ({ key, value }) => { if (key === 'realSizes') this.group.visible = !value; }); // no gap left to draw in
    this.group = new THREE.Group();
    this.group.name = 'ion-arrows';
    sceneCtx.scene.add(this.group);
    sceneCtx.onFrame(() => this.#frame());
  }

  #frame() {
    const pairs = oxygensNearIons(this.model.molecules);
    const now = new Set(pairs.map(p => p.key));
    for (const [key, { group, material }] of [...this.#views]) {
      if (now.has(key)) continue;
      this.group.remove(group);
      material.dispose();
      this.#views.delete(key);
    }
    for (const pair of pairs) this.#place(this.#views.get(pair.key) ?? this.#create(pair.key), pair);
  }

  #create(key) {
    const material = new THREE.MeshBasicMaterial({ color: COLOR, transparent: true });
    const shaft = new THREE.Mesh(this.#shaft, material), head = new THREE.Mesh(this.#head, material);
    const group = new THREE.Group();
    group.add(shaft, head);
    this.group.add(group);
    const view = { group, material, shaft, head };
    this.#views.set(key, view);
    return view;
  }

  #place({ group, material, shaft, head }, { from, to, length }) {
    const room = length - HEAVY_RADIUS - ION_RADIUS - 2 * GAP;
    group.visible = room > HEAD_LENGTH; // no room while the two are pressed together
    if (!group.visible) return;
    const along = new THREE.Vector3(...to).sub(new THREE.Vector3(...from)).normalize();
    group.position.set(...from).addScaledVector(along, HEAVY_RADIUS + GAP);
    group.quaternion.setFromUnitVectors(Y, along);
    const shaftLength = Math.min(room, MAX_LENGTH) - HEAD_LENGTH;
    shaft.scale.y = Math.max(shaftLength, 1e-3);
    head.position.y = shaftLength;
    material.opacity = Math.min(1, (ION_VICINITY - length) / (ION_VICINITY - SHELL_RADIUS));
  }
}
