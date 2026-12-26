import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { IONS } from '../data/salts.js';
import { VDW_RADIUS } from '../data/elements.js';

const ION_SCALE = 0.6;         // drawn radius / ionic radius
const O_RADIUS = 0.32, H_RADIUS = 0.2, STICK_RADIUS = 0.07; // Å
const REAL_SIZE_OPACITY = 0.45; // water at real size fills the chamber: see-through, so that the ions stay visible
const BULK_SIZE = 0.55;        // size and brightness of water that surrounds no ion
const BULK_LIGHT = 0.3;
const FADE_TIME = 0.3;         // s for a molecule to light up or fade
const Y = new THREE.Vector3(0, 1, 0);
const COLORS = { o: new THREE.Color('#ff0d0d'), h: new THREE.Color('#ffffff'), stick: new THREE.Color('#b8c2d8') };

/** Draws ions and water from flat site positions (see sim/saltWater.js). */
export class SaltWaterViews {
  #ions = [];             // { mesh, label }
  #water = null;          // { o, h, stick: InstancedMesh, level: Float32Array (0 = bulk … 1 = highlighted) }
  #sphere = new THREE.SphereGeometry(1, 32, 24);
  #smallSphere = new THREE.SphereGeometry(1, 14, 10);
  #cylinder = new THREE.CylinderGeometry(STICK_RADIUS, STICK_RADIUS, 1, 8);

  constructor({ sceneCtx, settings }) {
    this.settings = settings;
    this.group = new THREE.Group();
    this.group.name = 'salt-water';
    sceneCtx.scene.add(this.group);
    this.halo = new THREE.Mesh(this.#sphere, new THREE.MeshBasicMaterial({ color: 0x7fb2ff, transparent: true, opacity: 0.25, side: THREE.BackSide, depthWrite: false }));
    this.halo.visible = false;
    this.contacts = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xcbd5e1, transparent: true, opacity: 0.6 }));
    this.contacts.frustumCulled = false;
    this.group.add(this.halo, this.contacts);
  }

  get ionMeshes() { return this.#ions.map(i => i.mesh); }

  clear() {
    for (const { mesh, label } of this.#ions) {
      label.element.remove();
      mesh.material.dispose();
      this.group.remove(mesh);
    }
    this.#ions = [];
    if (this.#water) for (const m of [this.#water.o, this.#water.h, this.#water.stick]) {
      this.group.remove(m);
      m.material.dispose();
      m.dispose();
    }
    this.#water = null;
    this.halo.visible = this.contacts.visible = false;
  }

  /** Builds the objects for a salt and a number of water molecules. */
  build(salt, waterCount) {
    this.clear();
    this.salt = salt;
    this.#ions = salt.ions.map(({ id }, k) => {
      const ion = IONS[id];
      const mesh = new THREE.Mesh(this.#sphere, new THREE.MeshStandardMaterial({ color: ion.color, roughness: 0.35, metalness: 0.05 }));
      mesh.scale.setScalar(ion.radius * ION_SCALE);
      mesh.userData.ion = k;
      const el = document.createElement('div');
      el.className = `atom-label charge-label ${ion.charge > 0 ? 'positive' : 'negative'}`;
      el.textContent = ion.formula;
      const label = new CSS2DObject(el);
      mesh.add(label);
      this.group.add(mesh);
      return { mesh, label };
    });
    const many = (geometry, count) => {
      const mesh = new THREE.InstancedMesh(geometry, new THREE.MeshStandardMaterial({ roughness: 0.4, metalness: 0.05 }), count);
      mesh.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
      mesh.setColorAt(0, COLORS.h); // creates the colour buffer
      mesh.frustumCulled = false;
      this.group.add(mesh);
      return mesh;
    };
    this.#water = {
      o: many(this.#smallSphere, waterCount), h: many(this.#smallSphere, 2 * waterCount), stick: many(this.#cylinder, 2 * waterCount),
      level: new Float32Array(waterCount),
    };
    this.contacts.geometry.dispose();
    this.contacts.geometry = new THREE.BufferGeometry();
    const n = salt.ions.length;
    this.contacts.geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * n * n), 3));
  }

  /**
   * @param sites     flat positions
   * @param shell     per water molecule: 1 = highlight it
   * @param selected  index of the selected ion, or null
   * @param dt        seconds since the last frame, for fading (Infinity = at once)
   */
  update(sites, shell, selected, dt) {
    const { o, h, stick, level } = this.#water;
    const mode = this.settings.get('water');
    const real = this.settings.get('realSizes');
    const bulk = mode === 'only' ? 0 : real ? 1 : BULK_SIZE;
    const rO = real ? VDW_RADIUS.O : O_RADIUS, rH = real ? VDW_RADIUS.H : H_RADIUS;
    for (const { material } of [o, h]) {
      if (material.transparent === real) continue;
      material.transparent = real;
      material.opacity = real ? REAL_SIZE_OPACITY : 1;
      material.needsUpdate = true;
    }
    stick.visible = !real; // hidden inside the atoms
    const step = dt / FADE_TIME;
    const matrix = new THREE.Matrix4(), color = new THREE.Color(), turn = new THREE.Quaternion();
    const pO = new THREE.Vector3(), pH = new THREE.Vector3(), along = new THREE.Vector3(), size = new THREE.Vector3();
    const none = new THREE.Quaternion();
    for (let m = 0; m < level.length; m++) {
      const target = shell[m] || (mode === 'all' && selected === null) ? 1 : 0;
      level[m] += Math.max(-step, Math.min(step, target - level[m]));
      const s = bulk + (1 - bulk) * level[m], light = BULK_LIGHT + (1 - BULK_LIGHT) * level[m];
      pO.fromArray(sites, 9 * m);
      o.setMatrixAt(m, matrix.compose(pO, none, size.setScalar(rO * s)));
      o.setColorAt(m, color.copy(COLORS.o).multiplyScalar(light));
      for (let k = 0; k < 2; k++) {
        const i = 2 * m + k;
        pH.fromArray(sites, 9 * m + 3 + 3 * k);
        h.setMatrixAt(i, matrix.compose(pH, none, size.setScalar(rH * s)));
        h.setColorAt(i, color.copy(COLORS.h).multiplyScalar(light));
        along.subVectors(pH, pO);
        const length = along.length();
        turn.setFromUnitVectors(Y, along.divideScalar(length));
        stick.setMatrixAt(i, matrix.compose(pH.add(pO).multiplyScalar(0.5), turn, size.set(s, s ? length : 0, s)));
        stick.setColorAt(i, color.copy(COLORS.stick).multiplyScalar(light));
      }
    }
    for (const mesh of [o, h, stick]) mesh.instanceMatrix.needsUpdate = mesh.instanceColor.needsUpdate = true;

    const first = 9 * level.length;
    this.#ions.forEach(({ mesh, label }, j) => {
      mesh.position.fromArray(sites, first + 3 * j);
      mesh.scale.setScalar(IONS[this.salt.ions[j].id].radius * (real ? 1 : ION_SCALE));
      label.visible = this.settings.get('showLabels');
    });
    this.halo.visible = selected !== null;
    if (selected !== null) {
      const { mesh } = this.#ions[selected];
      this.halo.position.copy(mesh.position);
      this.halo.scale.setScalar(mesh.scale.x + 0.35);
    }
    this.#drawContacts();
  }

  /** Lines between ions of opposite charge that touch. */
  #drawContacts() {
    const { salt, contacts } = this;
    const attribute = contacts.geometry.getAttribute('position');
    let k = 0;
    for (let i = 0; i < this.#ions.length; i++) for (let j = i + 1; j < this.#ions.length; j++) {
      if (IONS[salt.ions[i].id].charge * IONS[salt.ions[j].id].charge > 0) continue;
      const a = this.#ions[i].mesh.position, b = this.#ions[j].mesh.position;
      if (a.distanceTo(b) >= salt.contact) continue;
      attribute.setXYZ(k++, a.x, a.y, a.z);
      attribute.setXYZ(k++, b.x, b.y, b.z);
    }
    contacts.geometry.setDrawRange(0, k);
    attribute.needsUpdate = true;
    contacts.visible = k > 0;
  }
}
