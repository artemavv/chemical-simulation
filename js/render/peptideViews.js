import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { getElement } from '../data/elements.js';
import { helixAxis } from '../chem/peptide.js';
import { HYDROGEN_BOND_COLOR } from './hydrogenBondViews.js';

const HEAVY_RADIUS = 0.3;      // Å, ball-and-stick sizes
const H_RADIUS = 0.18;
const STICK_RADIUS = 0.07;
const TRACE_RADIUS = 0.22;     // tube along the Cα spiral
const DASH_RADIUS = 0.05;
const DASHES = 5;
const DASH_SHARE = 0.55;       // dash / (dash + gap)
const ARROW_RADIUS = 0.6;      // cone at the C-terminal end of a strand
const ARROW_LENGTH = 1.3;
const LINK_RADIUS = 0.07;      // loops between strands (not built, only hinted)
export const TRACE_COLOR = '#a78bfa';
export const LINK_COLOR = '#94a3b8';
export const HIGHLIGHT_COLOR = '#facc15';
const Y = new THREE.Vector3(0, 1, 0);

/**
 * Draws peptide chains whose atoms move (see sim/peptideSim.js, sim/sheetSim.js): ball-and-stick
 * atoms, a translucent tube along the Cα atoms of each chain (the spiral of a helix; for β-strands
 * with an arrowhead at the C-terminus), dashed hydrogen bonds, residue labels and, for a sheet, thin
 * lines for the loops that would join the strands. Call update() with new positions and the
 * current hydrogen bonds. One residue pair can be highlighted (its bond turns yellow, the others dim).
 *
 * Atoms may carry `chain` (default 0) and `label` (default: the residue number).
 */
export class PeptideViews {
  #atoms = [];               // meshes, in topology order
  #sticks = [];              // { mesh, i, j }
  #chains = [];              // { ca: atom indices of Cα in order, cb, trace, arrow }
  #links = [];               // { mesh, link }
  #arrows;
  #labels = new Map();       // residue → { label, element, ca, cb, chain, index }
  #bonds = new Map();        // hydrogen-bond key → { group, dashes, material, bond }
  #highlight = null;         // { acceptorResidue, donorResidue } or null
  #positions = null;

  /**
   * @param arrows  draw an arrowhead at the C-terminal end of each chain (β-strands)
   * @param links   loops between chains: { atoms: [i, j], kind: 'hairpin' | 'crossover' }
   */
  constructor({ sceneCtx, topology, arrows = false, links = [] }) {
    this.group = new THREE.Group();
    this.group.name = 'peptide';
    sceneCtx.scene.add(this.group);
    const { atoms, bonds } = topology;
    this.#arrows = arrows;

    const materials = new Map();
    const solid = symbol => {
      if (!materials.has(symbol)) materials.set(symbol, new THREE.MeshStandardMaterial({ color: getElement(symbol).color, roughness: 0.35, metalness: 0.05 }));
      return materials.get(symbol);
    };
    const heavySphere = new THREE.SphereGeometry(HEAVY_RADIUS, 28, 20), hSphere = new THREE.SphereGeometry(H_RADIUS, 20, 14);
    for (const atom of atoms) {
      const mesh = new THREE.Mesh(atom.symbol === 'H' ? hSphere : heavySphere, solid(atom.symbol));
      this.group.add(mesh);
      this.#atoms.push(mesh);
    }
    this.stick = new THREE.CylinderGeometry(STICK_RADIUS, STICK_RADIUS, 1, 12);
    const stickMaterial = new THREE.MeshStandardMaterial({ color: 0xb8c2d8, roughness: 0.5 });
    for (const [i, j] of bonds) {
      const mesh = new THREE.Mesh(this.stick, stickMaterial);
      this.group.add(mesh);
      this.#sticks.push({ mesh, i, j });
    }

    const traceMaterial = new THREE.MeshStandardMaterial({ color: TRACE_COLOR, roughness: 0.6, transparent: true, opacity: 0.35, depthWrite: false });
    const arrowGeometry = new THREE.ConeGeometry(ARROW_RADIUS, ARROW_LENGTH, 24);
    const chainCount = Math.max(...atoms.map(a => a.chain ?? 0)) + 1;
    for (let c = 0; c < chainCount; c++) {
      const of = name => atoms.flatMap((a, k) => (a.name === name && (a.chain ?? 0) === c ? [k] : []));
      const trace = new THREE.Mesh(new THREE.BufferGeometry(), traceMaterial);
      trace.renderOrder = 1;
      this.group.add(trace);
      let arrow = null;
      if (arrows) {
        arrow = new THREE.Mesh(arrowGeometry, traceMaterial);
        arrow.renderOrder = 1;
        this.group.add(arrow);
      }
      this.#chains.push({ ca: of('CA'), cb: of('CB'), trace, arrow });
    }

    const linkMaterial = new THREE.MeshStandardMaterial({ color: LINK_COLOR, roughness: 0.7, transparent: true, opacity: 0.55, depthWrite: false });
    for (const link of links) {
      const mesh = new THREE.Mesh(new THREE.BufferGeometry(), linkMaterial);
      this.group.add(mesh);
      this.#links.push({ mesh, link });
    }

    this.dash = new THREE.CylinderGeometry(DASH_RADIUS, DASH_RADIUS, 1, 8);

    this.#chains.forEach(({ ca, cb }, chain) => ca.forEach((k, index) => {
      const element = document.createElement('div');
      element.className = 'atom-label residue-label';
      element.textContent = atoms[k].label ?? atoms[k].residue;
      const label = new CSS2DObject(element);
      this.group.add(label);
      this.#labels.set(atoms[k].residue, { label, element, ca: k, cb: cb[index], chain, index });
    }));
  }

  /** Shows or hides everything this draws. */
  set visible(on) { this.group.visible = on; }

  /**
   * @param positions  [x, y, z] per atom
   * @param bonds      current hydrogen bonds: { hydrogen, acceptor, donorResidue, acceptorResidue }
   */
  update(positions, bonds) {
    this.#positions = positions;
    const v = k => new THREE.Vector3(...positions[k]);
    this.#atoms.forEach((mesh, k) => mesh.position.set(...positions[k]));
    for (const { mesh, i, j } of this.#sticks) place(mesh, v(i), v(j));

    const traces = this.#chains.map(({ ca: indices, trace, arrow }) => {
      const ca = indices.map(v);
      trace.geometry.dispose();
      trace.geometry = new THREE.TubeGeometry(new ChainCurve(ca), ca.length * 16, TRACE_RADIUS, 10, false);
      if (arrow) { // just past the last Cα, along the strand (Cα two back: the zigzag cancels)
        const n = ca.length, along = ca[n - 1].clone().sub(ca[Math.max(0, n - 3)]).normalize();
        arrow.position.copy(ca[n - 1]).addScaledVector(along, ARROW_LENGTH / 2);
        arrow.quaternion.setFromUnitVectors(Y, along);
      }
      return ca;
    });

    // residue labels next to each Cα: outside the spiral of a helix; on the side-chain side of a strand,
    // so they stay clear of the hydrogen bonds between strands
    for (const { label, ca, cb, chain, index } of this.#labels.values()) {
      const trace = traces[chain], p = trace[index];
      const outward = !this.#arrows && index > 0 && index < trace.length - 1
        ? p.clone().sub(trace[index - 1].clone().add(trace[index + 1]).multiplyScalar(0.5))
        : v(cb).sub(v(ca));
      label.position.copy(p).addScaledVector(outward.normalize(), 0.9).add(new THREE.Vector3(0, 0.35, 0));
    }

    for (const { mesh, link } of this.#links) {
      mesh.geometry.dispose();
      mesh.geometry = new THREE.TubeGeometry(this.#loopCurve(link, traces), 32, LINK_RADIUS, 6, false);
    }

    // hydrogen bonds: create new ones, drop broken ones, move the rest
    const seen = new Set();
    for (const bond of bonds) {
      const key = `${bond.hydrogen}-${bond.acceptor}`;
      seen.add(key);
      let view = this.#bonds.get(key);
      if (!view) {
        const material = new THREE.MeshBasicMaterial({ color: HYDROGEN_BOND_COLOR, transparent: true });
        const dashes = Array.from({ length: DASHES }, () => new THREE.Mesh(this.dash, material));
        const group = new THREE.Group();
        group.add(...dashes);
        this.group.add(group);
        view = { group, dashes, material, bond };
        this.#bonds.set(key, view);
        this.#style(view);
      }
      view.bond = bond;
      this.#placeDashes(view, v(bond.hydrogen), v(bond.acceptor));
    }
    for (const [key, view] of this.#bonds) {
      if (seen.has(key)) continue;
      this.group.remove(view.group);
      view.material.dispose();
      this.#bonds.delete(key);
    }
  }

  /**
   * A loop between the Cα atoms of a link, as a smooth curve: a hairpin bulges out past the strand
   * ends; a crossover arches in front of the sheet from one end of it to the other.
   */
  #loopCurve({ atoms: [i, j], chains: [c, d], kind }, traces) {
    const p = new THREE.Vector3(...this.#positions[i]), q = new THREE.Vector3(...this.#positions[j]);
    const a = traces[c], b = traces[d];
    const along = a[a.length - 1].clone().sub(a[0]).normalize();                 // first strand, N → C
    const centre = t => t.reduce((s, x) => s.add(x), new THREE.Vector3()).divideScalar(t.length);
    const across = centre(b).sub(centre(a));
    const normal = along.clone().cross(across).normalize();
    if (kind === 'hairpin')
      return new THREE.CubicBezierCurve3(p, p.clone().addScaledVector(along, 2.2), q.clone().addScaledVector(along, 2.2), q);
    return new THREE.CubicBezierCurve3(p, p.clone().addScaledVector(along, 2.5).addScaledVector(normal, 6),
      q.clone().addScaledVector(along, -2.5).addScaledVector(normal, 6), q);
  }

  /** Highlights the bond C=O(acceptorResidue) ··· H–N(donorResidue) and its residues; null: none. */
  highlight(pair) {
    this.#highlight = pair;
    for (const view of this.#bonds.values()) this.#style(view);
    for (const [residue, { element }] of this.#labels)
      element.classList.toggle('selected', !!pair && (residue === pair.acceptorResidue || residue === pair.donorResidue));
  }

  #style(view) {
    const h = this.#highlight;
    const on = h && view.bond.acceptorResidue === h.acceptorResidue && view.bond.donorResidue === h.donorResidue;
    view.material.color.set(on ? HIGHLIGHT_COLOR : HYDROGEN_BOND_COLOR);
    view.material.opacity = !h || on ? 1 : 0.25;
  }

  /** Dashes from the H atom to the O atom, leaving the atom spheres free. */
  #placeDashes({ dashes }, from, to) {
    const dir = to.clone().sub(from).normalize();
    const start = from.clone().addScaledVector(dir, H_RADIUS + 0.05);
    const end = to.clone().addScaledVector(dir, -(HEAVY_RADIUS + 0.05));
    const period = end.clone().sub(start).divideScalar(DASHES - (1 - DASH_SHARE));
    dashes.forEach((dash, k) => {
      const a = start.clone().addScaledVector(period, k);
      place(dash, a, a.clone().addScaledVector(period, DASH_SHARE));
    });
  }
}

/**
 * Smooth curve through the Cα atoms. Where four neighbouring Cα atoms wind like a helix, the curve
 * between the middle two follows that local helix (instead of cutting the corners); elsewhere it is
 * a Catmull–Rom spline. Parameter t runs evenly over the segments.
 */
class ChainCurve extends THREE.Curve {
  constructor(points) {
    super();
    this.points = points;
    this.spline = new THREE.CatmullRomCurve3(points, false, 'centripetal');
    this.segments = points.slice(0, -1).map((_, k) => localHelix(points, k));
  }

  getPoint(t, target = new THREE.Vector3()) {
    const f = t * (this.points.length - 1);
    const k = Math.min(Math.floor(f), this.points.length - 2), u = f - k;
    const helix = this.segments[k];
    if (!helix) return this.spline.getPoint(t, target);
    const { a, b, axis, point, e1, e2 } = helix;
    const axial = a.axial + (b.axial - a.axial) * u, radius = a.radius + (b.radius - a.radius) * u;
    const angle = a.angle + (b.angle - a.angle) * u;
    return target.copy(point).addScaledVector(axis, axial)
      .addScaledVector(e1, radius * Math.cos(angle)).addScaledVector(e2, radius * Math.sin(angle));
  }
}

/** Local helix for the segment between Cα k and k + 1 (from Cα k − 1 … k + 2), or null. */
function localHelix(points, k) {
  const first = Math.max(0, Math.min(k - 1, points.length - 4));
  if (points.length < 4) return null;
  const window = points.slice(first, first + 4).map(p => p.toArray());
  const { direction, point, radius, perTurn } = helixAxis(window);
  if (!direction || !(radius > 1.5 && radius < 3.2 && perTurn > 3 && perTurn < 4.4)) return null; // not helical here
  const axis = new THREE.Vector3(...direction), origin = new THREE.Vector3(...point);
  const e1 = new THREE.Vector3().subVectors(points[k], origin).projectOnPlane(axis).normalize();
  const e2 = new THREE.Vector3().crossVectors(axis, e1);
  const coordinates = p => {
    const d = new THREE.Vector3().subVectors(p, origin);
    const axial = d.dot(axis), radial = d.clone().addScaledVector(axis, -axial);
    return { axial, radius: radial.length(), angle: Math.atan2(radial.dot(e2), radial.dot(e1)) };
  };
  const a = coordinates(points[k]), b = coordinates(points[k + 1]);
  if (b.angle - a.angle > Math.PI) b.angle -= 2 * Math.PI; // shortest turn
  if (a.angle - b.angle > Math.PI) b.angle += 2 * Math.PI;
  return { a, b, axis, point: origin, e1, e2 };
}

/** Cylinder of unit height along y, stretched from a to b. */
function place(mesh, a, b) {
  const along = b.clone().sub(a);
  mesh.position.copy(a).addScaledVector(along, 0.5);
  mesh.scale.y = along.length();
  mesh.quaternion.setFromUnitVectors(Y, along.normalize());
}
