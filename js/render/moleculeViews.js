import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { getElement } from '../data/elements.js';
import { getMolecule } from '../data/molecules.js';
import { slaterZeff } from '../chem/orbitals.js';
import { HYBRID_COEFFICIENTS } from '../chem/bondedOrbitals.js';
import { sigmaClip } from '../chem/orbitalMeshes.js';
import { normalize, scale, sub } from '../chem/vec.js';
import { ORBITAL_COLORS, createOrbitalMaterial, fillGeometry } from './orbitalSurfaces.js';

const HEAVY_RADIUS = 0.34;     // Å, ball-and-stick sizes
const H_RADIUS = 0.22;
const STICK_RADIUS = 0.075;
const PICK_RADIUS = 0.95;      // invisible sphere that makes a molecule easy to grab
export const BOUNDARY = 0.9;          // share of the electron probability inside an orbital surface
const Z = new THREE.Vector3(0, 0, 1), Y = new THREE.Vector3(0, 1, 0);
const [SP3_S, SP3_P] = HYBRID_COEFFICIENTS.sp3;

/** sp³ hybrid of a heavy atom along unit vector `dir`. */
export function sp3Orbital(symbol, dir = [0, 0, 1]) {
  const n = getElement(symbol).valenceShell;
  return { n, zeff: slaterZeff(symbol, n), s: SP3_S, p: scale(dir, SP3_P) };
}
export const hydrogenOrbital = () => ({ n: 1, zeff: slaterZeff('H', 1), s: 1, p: [0, 0, 0] });

/**
 * Draws the molecules of a MoleculeModel: ball-and-stick, lone pairs (boundary surfaces), σ-bond
 * overlap volumes and δ+ / δ− labels. Molecules are rigid, so each species' surfaces are built once
 * (in a worker) and every molecule just carries them along.
 */
export class MoleculeViews {
  #views = new Map();       // id → { group, pick, halo, materials, lone, sigma, labels }
  #species = new Map();     // species id → { lone: BufferGeometry, sigma: BufferGeometry[] }
  #spheres = { heavy: new THREE.SphereGeometry(HEAVY_RADIUS, 32, 24), h: new THREE.SphereGeometry(H_RADIUS, 24, 18) };
  #stick = new THREE.CylinderGeometry(STICK_RADIUS, STICK_RADIUS, 1, 14);
  #pickSphere = new THREE.SphereGeometry(PICK_RADIUS, 12, 8);
  #haloSphere = new THREE.SphereGeometry(1.25, 28, 20);
  #hoverId = null;

  /** @param shared  uniforms for orbital materials (see createOrbitalMaterial) */
  constructor({ sceneCtx, model, settings, workers, shared }) {
    Object.assign(this, { model, settings, workers, shared });
    this.group = new THREE.Group();
    this.group.name = 'molecules';
    sceneCtx.scene.add(this.group);
    model.on('added', m => this.#add(m));
    model.on('removed', m => this.#remove(m.id));
    model.on('moved', () => this.#sync());
    model.on('selection-changed', () => this.#highlight());
    settings.on('changed', () => this.#applySettings());
  }

  get meshes() { return [...this.#views.values()].map(v => v.pick); }

  setHover(id) {
    if (id === this.#hoverId) return;
    this.#hoverId = id;
    this.#highlight();
  }

  /** Orbital geometries of a species in its body frame; empty at first, filled in by the workers. */
  #surfaces(speciesId) {
    let entry = this.#species.get(speciesId);
    if (entry) return entry;
    const { heavy, atoms } = getMolecule(speciesId);
    const build = (type, args) => {
      const geometry = new THREE.BufferGeometry();
      this.workers.run(type, args).then(r => r && fillGeometry(geometry, r)).catch(error => console.error('molecule surface failed', error));
      return geometry;
    };
    const [x, ...hs] = atoms.map(a => a.position);
    const toH = hs.map(h => normalize(sub(h, x)));
    entry = {
      lone: build('shape', [sp3Orbital(heavy), BOUNDARY]),
      sigma: hs.map((h, k) => build('overlap', [sp3Orbital(heavy, toH[k]), x, hydrogenOrbital(), h, undefined,
        sigmaClip(x, toH[k], toH.filter((_, o) => o !== k))])),
    };
    this.#species.set(speciesId, entry);
    return entry;
  }

  #add(molecule) {
    const species = getMolecule(molecule.species);
    const surfaces = this.#surfaces(molecule.species);
    const group = new THREE.Group();
    const materials = [];
    const own = material => { materials.push(material); return material; };
    const heavyPosition = new THREE.Vector3(...species.atoms[0].position);

    const solid = symbol => own(new THREE.MeshStandardMaterial({ color: getElement(symbol).color, roughness: 0.35, metalness: 0.05 }));
    const heavyMaterial = solid(species.heavy), hMaterial = solid('H');
    const stickMaterial = own(new THREE.MeshStandardMaterial({ color: 0xb8c2d8, roughness: 0.5 }));
    const labels = [];
    species.atoms.forEach((atom, k) => {
      const mesh = new THREE.Mesh(k ? this.#spheres.h : this.#spheres.heavy, k ? hMaterial : heavyMaterial);
      mesh.position.set(...atom.position);
      group.add(mesh);
      if (k) {
        const stick = new THREE.Mesh(this.#stick, stickMaterial);
        const along = mesh.position.clone().sub(heavyPosition);
        stick.position.copy(heavyPosition).addScaledVector(along, 0.5);
        stick.scale.y = along.length();
        stick.quaternion.setFromUnitVectors(Y, along.normalize());
        group.add(stick);
      }
      const el = document.createElement('div');
      el.className = `atom-label charge-label ${k ? 'positive' : 'negative'}`;
      const label = new CSS2DObject(el);
      label.center.set(0.5, 0.5);
      label.position.copy(mesh.position);
      label.userData = { symbol: atom.symbol, charge: k ? 'δ+' : 'δ−' };
      group.add(label);
      labels.push(label);
    });

    const surface = (geometry, options) => {
      const mesh = new THREE.Mesh(geometry, own(createOrbitalMaterial(this.shared, { alpha: 1, fade: { value: 1 }, ...options })));
      mesh.frustumCulled = false; // the geometry arrives later
      mesh.renderOrder = 1;
      group.add(mesh);
      return mesh;
    };
    const lone = species.lonePairDirections.map(d => {
      const mesh = surface(surfaces.lone, { color: ORBITAL_COLORS.lone, baseAlpha: 0.08, rimAlpha: 0.5 });
      mesh.position.copy(heavyPosition);
      mesh.quaternion.setFromUnitVectors(Z, new THREE.Vector3(...d));
      return mesh;
    });
    const sigma = surfaces.sigma.map(g => surface(g, { color: ORBITAL_COLORS.sigmaOverlap, baseAlpha: 0.2, rimAlpha: 0.6 }));

    const halo = new THREE.Mesh(this.#haloSphere, own(new THREE.MeshBasicMaterial({ color: 0x7fb2ff, transparent: true, opacity: 0.16, side: THREE.BackSide, depthWrite: false })));
    const pick = new THREE.Mesh(this.#pickSphere, own(new THREE.MeshBasicMaterial()));
    pick.visible = false; // only for picking: the raycaster ignores visibility
    pick.userData.itemId = molecule.id;
    group.add(halo, pick);

    this.group.add(group);
    this.#views.set(molecule.id, { group, pick, halo, materials, lone, sigma, labels });
    this.#sync();
    this.#applySettings();
    this.#highlight();
  }

  #remove(id) {
    const view = this.#views.get(id);
    this.group.remove(view.group);
    for (const m of view.materials) m.dispose();
    for (const l of view.labels) l.element.remove();
    this.#views.delete(id);
    if (this.#hoverId === id) this.#hoverId = null;
  }

  #sync() {
    const matrix = new THREE.Matrix4();
    for (const m of this.model.molecules) {
      const { group } = this.#views.get(m.id) ?? {};
      if (!group) continue;
      const R = m.rotation;
      matrix.set(R[0], R[1], R[2], 0, R[3], R[4], R[5], 0, R[6], R[7], R[8], 0, 0, 0, 0, 1);
      group.quaternion.setFromRotationMatrix(matrix);
      group.position.set(...m.position);
    }
  }

  #applySettings() {
    const s = this.settings;
    const symbols = s.get('showSymbols'), charges = s.get('showCharges');
    for (const { lone, sigma, labels } of this.#views.values()) {
      for (const mesh of lone) mesh.visible = s.get('showLonePairs');
      for (const mesh of sigma) mesh.visible = s.get('showSigma');
      for (const label of labels) {
        const { symbol, charge } = label.userData;
        label.visible = symbols || charges;
        label.element.textContent = [symbols && symbol, charges && charge].filter(Boolean).join(' ');
      }
    }
  }

  #highlight() {
    for (const [id, { halo }] of this.#views) {
      halo.visible = id === this.model.selectedId || id === this.#hoverId;
      halo.material.opacity = id === this.model.selectedId ? 0.15 : 0.08;
    }
  }
}
