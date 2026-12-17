import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';

export const BOND_COLORS = { sigma: '#facc15', pi: '#e879f9' };
const LABELS = { 1: 'σ', 2: 'σ+π', 3: 'σ+2π' };

/** Dashed lines between atoms that will bond (after Start), labelled σ / σ+π / σ+2π. */
export class BondPreview {
  constructor(sceneCtx, model, session) {
    this.model = model;
    this.group = new THREE.Group();
    this.group.name = 'bond-preview';
    sceneCtx.scene.add(this.group);
    session.on('analysis', analysis => this.#render(analysis));
    model.on('atom-moved', () => this.#follow());
  }

  /** Hides the line and label of broken bonds. */
  setBroken(isBroken) {
    for (const { line, label, bond } of this.items ?? []) line.visible = label.visible = !isBroken(bond.a, bond.b);
  }

  /** Keeps lines and labels attached to the atoms while they move. */
  #follow() {
    for (const { line, label, bond } of this.items ?? []) {
      const a = this.model.getAtom(bond.a)?.position;
      const b = this.model.getAtom(bond.b)?.position;
      if (!a || !b) continue;
      const attr = line.geometry.attributes.position;
      attr.setXYZ(0, ...a);
      attr.setXYZ(1, ...b);
      attr.needsUpdate = true;
      line.computeLineDistances();
      label.position.set((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2);
    }
  }

  #render(analysis) {
    for (const child of [...this.group.children]) {
      this.group.remove(child);
      if (child.isCSS2DObject) child.element.remove();
      else { child.geometry.dispose(); child.material.dispose(); }
    }
    this.items = [];
    if (!analysis) return;
    for (const bond of analysis.bonds) {
      const a = new THREE.Vector3().fromArray(this.model.getAtom(bond.a).position);
      const b = new THREE.Vector3().fromArray(this.model.getAtom(bond.b).position);
      const color = bond.order > 1 ? BOND_COLORS.pi : BOND_COLORS.sigma;
      const line = new THREE.Line(
        new THREE.BufferGeometry().setFromPoints([a, b]),
        new THREE.LineDashedMaterial({ color, dashSize: 0.18, gapSize: 0.12, transparent: true, opacity: 0.55 }),
      );
      line.computeLineDistances();
      line.raycast = () => {};
      this.group.add(line);

      const el = document.createElement('div');
      el.className = 'bond-label';
      el.style.color = color;
      el.textContent = LABELS[bond.order];
      const label = new CSS2DObject(el);
      label.position.copy(a).add(b).multiplyScalar(0.5);
      this.group.add(label);
      this.items.push({ line, label, bond });
    }
  }
}
