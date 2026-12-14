import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { getElement, radiusAngstrom } from '../data/elements.js';

/** Sphere scale relative to the covalent radius, per display mode. */
export const SIZE_MODES = {
  covalent: 1.0,
  nucleus: 0.2,
};

const HOVER_EMISSIVE = new THREE.Color(0x15213a);
const SELECT_EMISSIVE = new THREE.Color(0x15213a); // subtle: element color must stay recognizable; the halo marks selection
const NO_EMISSIVE = new THREE.Color(0x000000);

/** Keeps sphere meshes and labels in sync with the chamber model. */
export class AtomViews {
  #views = new Map();
  #sphere = new THREE.SphereGeometry(1, 40, 28);
  #haloGeometry = new THREE.SphereGeometry(1, 32, 20);
  #hoverId = null;

  constructor(sceneCtx, model, settings) {
    this.model = model;
    this.settings = settings;
    this.group = new THREE.Group();
    this.group.name = 'atoms';
    sceneCtx.scene.add(this.group);

    for (const atom of model.atoms) this.#add(atom);
    model.on('atom-added', atom => this.#add(atom));
    model.on('atom-moved', atom => this.#sync(atom));
    model.on('atom-removed', atom => this.#remove(atom.id));
    model.on('cleared', () => { for (const id of [...this.#views.keys()]) this.#remove(id); });
    model.on('selection-changed', () => this.#refreshHighlight());
    settings.on('changed', ({ key }) => {
      if (key === 'sizeMode') for (const atom of model.atoms) this.#sync(atom);
    });
  }

  get meshes() { return [...this.#views.values()].map(v => v.mesh); }

  /** Marks atoms (by id) whose label should show a warning, e.g. atoms that could not bond. */
  setFlagged(ids) {
    for (const [id, view] of this.#views) view.label.element.classList.toggle('flagged', ids.has(id));
  }

  setHover(id) {
    if (id === this.#hoverId) return;
    this.#hoverId = id;
    this.#refreshHighlight();
  }

  #radius(symbol) {
    return radiusAngstrom(symbol) * SIZE_MODES[this.settings.get('sizeMode')];
  }

  #add(atom) {
    const el = getElement(atom.symbol);
    const material = new THREE.MeshStandardMaterial({ color: el.color, roughness: 0.35, metalness: 0.05 });
    const mesh = new THREE.Mesh(this.#sphere, material);
    mesh.userData.atomId = atom.id;

    const halo = new THREE.Mesh(
      this.#haloGeometry,
      new THREE.MeshBasicMaterial({ color: 0x7fb2ff, transparent: true, opacity: 0.28, side: THREE.BackSide, depthWrite: false }),
    );
    halo.visible = false;
    halo.raycast = () => {}; // never pickable

    const labelEl = document.createElement('div');
    labelEl.className = 'atom-label';
    labelEl.textContent = el.symbol;
    const label = new CSS2DObject(labelEl);

    this.group.add(mesh, halo, label);
    this.#views.set(atom.id, { mesh, halo, label });
    this.#sync(atom);
    this.#refreshHighlight();
  }

  #sync(atom) {
    const view = this.#views.get(atom.id);
    if (!view) return;
    const r = this.#radius(atom.symbol);
    view.mesh.position.fromArray(atom.position);
    view.mesh.scale.setScalar(r);
    view.halo.position.fromArray(atom.position);
    view.halo.scale.setScalar(r * 1.35 + 0.05);
    view.label.position.set(atom.position[0], atom.position[1] + r + 0.3, atom.position[2]);
  }

  #remove(id) {
    const view = this.#views.get(id);
    if (!view) return;
    this.group.remove(view.mesh, view.halo, view.label);
    view.mesh.material.dispose();
    view.halo.material.dispose();
    view.label.element.remove();
    this.#views.delete(id);
    if (this.#hoverId === id) this.#hoverId = null;
  }

  #refreshHighlight() {
    const selected = this.model.selectedId;
    for (const [id, view] of this.#views) {
      const isSelected = id === selected;
      const isHover = id === this.#hoverId;
      view.mesh.material.emissive.copy(isSelected ? SELECT_EMISSIVE : isHover ? HOVER_EMISSIVE : NO_EMISSIVE);
      view.halo.visible = isSelected;
      view.label.element.classList.toggle('selected', isSelected);
    }
  }
}
