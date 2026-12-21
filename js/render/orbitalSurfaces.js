import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { atomicOrbitals } from '../chem/orbitals.js';
import { MeshWorkers } from './meshWorkers.js';
import { sigmaClip } from '../chem/orbitalMeshes.js';
import { add, sub, scale, dot, cross, distance, normalize, perpendicularPart, anyPerpendicular } from '../chem/vec.js';

/**
 * Colors for 'type' mode. Atomic p orbitals follow the x/y/z = red/green/blue axis convention.
 * In a molecule orbitals are colored by role. Yellow (σ) and magenta (π) mark overlap regions.
 */
export const ORBITAL_COLORS = {
  s: '#38bdf8',
  px: '#f87171',
  py: '#4ade80',
  pz: '#6d8bff',
  core: '#64748b',
  sigma: '#2dd4bf',       // orbital forming a σ bond (hybrid, s or p)
  pi: '#818cf8',          // p orbital forming a π bond
  lone: '#cbd5e1',        // lone pair
  radical: '#fb923c',     // single unpaired electron
  sigmaOverlap: '#facc15',
  piOverlap: '#e879f9',
  phasePositive: '#4f8dff',
  phaseNegative: '#ff6b4a',
};

/** Opacity by occupancy: a full orbital (2 e⁻) is clearest, an empty one a faint ghost. */
const OCCUPANCY_ALPHA = [0.3, 0.65, 1];

const vertexShader = /* glsl */ `
  attribute float phase;
  varying vec3 vNormal;
  varying vec3 vViewPos;
  varying float vPhase;
  void main() {
    vec4 mv = modelViewMatrix * vec4(position, 1.0);
    vViewPos = mv.xyz;
    vNormal = normalize(normalMatrix * normal);
    vPhase = phase;
    gl_Position = projectionMatrix * mv;
  }`;

/**
 * Semi-transparent "glass" with a clear boundary: faint where the surface faces the viewer,
 * strong at the silhouette (Fresnel-like rim), plus soft diffuse and specular light for shape.
 */
const fragmentShader = /* glsl */ `
  uniform vec3 uColor;
  uniform vec3 uColorPos;
  uniform vec3 uColorNeg;
  uniform float uPhaseMode;
  uniform float uAlpha;
  uniform float uBaseAlpha;
  uniform float uRimAlpha;
  uniform float uOpacity;
  uniform float uFade;
  varying vec3 vNormal;
  varying vec3 vViewPos;
  varying float vPhase;
  void main() {
    vec3 n = normalize(vNormal);
    if (!gl_FrontFacing) n = -n;
    vec3 v = normalize(-vViewPos);
    float facing = abs(dot(n, v));
    float rim = pow(1.0 - facing, 2.2);
    vec3 base = uPhaseMode > 0.5 ? (vPhase >= 0.0 ? uColorPos : uColorNeg) : uColor;
    vec3 L = normalize(vec3(0.35, 0.8, 0.5));
    float diffuse = 0.6 + 0.4 * max(dot(n, L), 0.0);
    float specular = pow(max(dot(reflect(-L, n), v), 0.0), 28.0) * 0.35;
    vec3 color = base * diffuse + vec3(specular) + base * rim * 0.5;
    float alpha = (uBaseAlpha + uRimAlpha * rim) * uAlpha * uOpacity * uFade;
    gl_FragColor = vec4(color, clamp(alpha, 0.0, 1.0));
  }`;

/**
 * Material of an orbital or overlap volume.
 * @param shared  uniforms shared between materials: uPhaseMode, uOpacity, uColorPos, uColorNeg
 * @param fade    uniform object { value } that fades a whole group of volumes
 */
export function createOrbitalMaterial(shared, { color, alpha, baseAlpha, rimAlpha, fade }) {
  return new THREE.ShaderMaterial({
    uniforms: {
      ...shared,
      uColor: { value: new THREE.Color(color) },
      uAlpha: { value: alpha },
      uBaseAlpha: { value: baseAlpha },
      uRimAlpha: { value: rimAlpha },
      uFade: fade,
    },
    vertexShader,
    fragmentShader,
    transparent: true,
    depthWrite: false,
    side: THREE.DoubleSide,
  });
}

const Z = new THREE.Vector3(0, 0, 1);
const tmp = new THREE.Vector3();
const REBUILD_TWIST = 0.2; // rad

/**
 * Orbitals drawn as boundary surfaces: the closed surface around the region that holds a chosen
 * share (`enclosed` setting, default 90 %) of the electron probability.
 *
 * Every atom has its isolated-atom ("atomic") orbitals. After Start, bonded atoms also get their
 * orbitals in the molecule ("bonded": hybrids, π orbitals, lone pairs); the sets crossfade via
 * setStage(). Each σ / π partner pair also gets an overlap volume (surface of the overlap density
 * ψA·ψB, see chem/orbitalMeshes.js), yellow (σ) or magenta (π), revealed by setStage({ sigma, pi }).
 *
 * Meshes are built in Web Workers. Orbital shapes are computed once in a canonical orientation
 * (p part along +z), cached, and rotated into place, so equal hybrids on many atoms share one mesh;
 * a mesh is created with an empty geometry that fills in when its shape arrives.
 */
export class OrbitalSurfaces {
  #atoms = new Map();      // atomId -> { group, symbol, atomic: Item[], bonded: Item[] | null }
  #shapes = new Map();     // canonical key -> { geometry, ready: Promise }
  #overlaps = [];          // { kind, a, b, indexA, indexB, mesh, snapshot, pending, strength }
  #overlapGeneration = 0;  // results of outdated overlap jobs are dropped
  #live = null;            // latest { live, positions, bonds } from updateLive()
  #shared;

  constructor(sceneCtx, model, settings) {
    this.sceneCtx = sceneCtx;
    this.model = model;
    this.settings = settings;
    this.workers = new MeshWorkers();
    this.group = new THREE.Group();
    this.group.name = 'orbital-surfaces';
    this.overlapGroup = new THREE.Group();
    this.overlapGroup.name = 'orbital-overlaps';
    sceneCtx.scene.add(this.group, this.overlapGroup);

    this.#shared = {
      uPhaseMode: { value: settings.get('colorMode') === 'phase' ? 1 : 0 },
      uOpacity: { value: settings.get('opacity') },
      uColorPos: { value: new THREE.Color(ORBITAL_COLORS.phasePositive) },
      uColorNeg: { value: new THREE.Color(ORBITAL_COLORS.phaseNegative) },
    };
    this.fades = {
      static: { value: 1 }, atomic: { value: 1 }, bonded: { value: 0 },
      sigma: { value: 0 }, pi: { value: 0 },
    };

    for (const atom of model.atoms) this.#add(atom);
    model.on('atom-added', atom => this.#add(atom));
    model.on('atom-moved', atom => this.#atoms.get(atom.id)?.group.position.fromArray(atom.position));
    model.on('atom-removed', atom => this.#remove(atom.id));
    model.on('cleared', () => { for (const id of [...this.#atoms.keys()]) this.#remove(id); });

    let rebuildTimer;
    settings.on('changed', ({ key, value }) => {
      if (key === 'colorMode') this.#shared.uPhaseMode.value = value === 'phase' ? 1 : 0;
      else if (key === 'opacity') this.#shared.uOpacity.value = value;
      else if (key === 'enclosed') {
        clearTimeout(rebuildTimer);
        rebuildTimer = setTimeout(() => this.#rebuildAll(), 150);
      } else this.#applyVisibility();
    });
  }

  get hasBonded() {
    return [...this.#atoms.values()].some(e => e.bonded);
  }

  /** Crossfade atomic → bonded orbitals and reveal overlap volumes. Values 0..1; omitted = unchanged. */
  setStage({ atomicFade, bondedFade, sigma, pi } = {}) {
    if (atomicFade !== undefined) this.fades.atomic.value = atomicFade;
    if (bondedFade !== undefined) this.fades.bonded.value = bondedFade;
    if (sigma !== undefined) this.fades.sigma.value = sigma;
    if (pi !== undefined) this.fades.pi.value = pi;
    this.#applyVisibility();
  }

  /**
   * Adds the in-molecule orbitals.
   * @param {Map<number, object[]>} orbitalsByAtom from bondedOrbitals()
   * @param {(atomId, orb) => object|null} partnerOf the overlapping orbital on the partner atom
   */
  setBonded(orbitalsByAtom, partnerOf) {
    this.clearBonded();
    this.partnerOf = partnerOf;
    this.orbitalsByAtom = orbitalsByAtom;
    for (const [id, orbitals] of orbitalsByAtom) {
      const entry = this.#atoms.get(id);
      if (!entry) continue;
      entry.bonded = orbitals.map(orb => this.#makeItem(entry.group, orb, this.fades.bonded));
      for (const item of entry.atomic) item.mesh.material.uniforms.uFade = this.fades.atomic;
    }
    // Atoms left without bonds: their orbitals fade out with all the others when only bonds are shown.
    for (const [id, entry] of this.#atoms) entry.unbonded = !orbitalsByAtom.has(id);
    this.#applyVisibility();
  }

  clearBonded() {
    this.#clearOverlaps();
    for (const entry of this.#atoms.values()) {
      if (!entry.bonded) continue;
      for (const { mesh } of entry.bonded) {
        entry.group.remove(mesh);
        mesh.material.dispose();
      }
      entry.bonded = null;
      for (const item of entry.atomic) item.mesh.material.uniforms.uFade = this.fades.static;
    }
    for (const entry of this.#atoms.values()) {
      if (!entry.unbonded) continue;
      entry.unbonded = false;
      for (const item of entry.atomic) item.mesh.material.uniforms.uFade = this.fades.static;
    }
    this.orbitalsByAtom = null;
    this.setStage({ atomicFade: 1, bondedFade: 0, sigma: 0, pi: 0 });
  }

  /**
   * Builds the overlap volumes of all σ / π partner pairs for the given atom positions
   * (Map atomId → [x, y, z]; normally the final geometry). Volumes appear as workers finish.
   */
  buildOverlaps(positions) {
    this.#clearOverlaps();
    if (!this.orbitalsByAtom) return;
    for (const [id, orbitals] of this.orbitalsByAtom) {
      orbitals.forEach((orb, index) => {
        if (orb.neighborId == null || id > orb.neighborId) return;
        const partner = this.partnerOf(id, orb);
        if (!partner) return;
        const partnerIndex = this.orbitalsByAtom.get(orb.neighborId).indexOf(partner);
        const overlap = { kind: orb.role, a: id, b: orb.neighborId, indexA: index, indexB: partnerIndex, mesh: null, snapshot: null, pending: false };
        this.#overlaps.push(overlap);
        this.#requestOverlap(overlap, positions, (atom, k) => normalize(this.orbitalsByAtom.get(atom)[k].p));
      });
    }
  }

  /**
   * Follows moving atoms: turns every orbital into its live direction, marks the orbitals of broken
   * bonds as unpaired electrons, and carries the overlap volumes along with their bonds. A volume
   * fades as its bond stretches, a π volume also as twisting turns its p orbitals apart.
   * @param {LiveOrbitals} live  already updated for `positions`
   * @param {Map<number, number[]>} positions
   * @param {{ isBroken(a, b): boolean, strength(a, b): number }} bonds  strength 1 = intact … 0
   */
  updateLive(live, positions, bonds) {
    for (const [id, entry] of this.#atoms) {
      entry.bonded?.forEach((item, k) => {
        const dir = live.direction(id, k);
        if (dir) item.mesh.quaternion.setFromUnitVectors(Z, tmp.fromArray(dir));
        if (item.orb.neighborId == null) return;
        const broken = bonds.isBroken(id, item.orb.neighborId);
        if (broken === !!item.broken) return;
        item.broken = broken;
        item.mesh.material.uniforms.uColor.value.set(ORBITAL_COLORS[broken ? 'radical' : this.#colorKey(item.orb)]);
      });
    }
    this.#live = { live, positions, bonds };
    for (const overlap of this.#overlaps) this.#follow(overlap);
    this.#applyVisibility();
  }

  /** Places one overlap volume for the latest updateLive() state, and refreshes it if it is outdated. */
  #follow(overlap) {
    if (!this.#live) return;
    const { live, positions, bonds } = this.#live;
    const { a, b, kind, mesh, snapshot } = overlap;
    const directionOf = (atom, k) => live.direction(atom, k);
    const frame = overlapFrame(overlap, positions, directionOf, this.orbitalsByAtom);
    overlap.strength = bonds.strength(a, b);
    if (kind === 'pi') overlap.strength *= live.piAlignment(a, overlap.indexA, b, overlap.indexB, frame.u) ** 2;
    if (!mesh) return;
    mesh.material.uniforms.uAlpha.value = overlap.strength;
    mesh.matrix.copy(carryMatrix(snapshot, frame));
    mesh.matrixWorldNeedsUpdate = true;
    // The cut faces of a σ volume depend on how its two ends are turned; rebuild when that changes.
    const drift = Math.abs(Math.sin((frame.twist - snapshot.twist) / 2)) * 2;
    if (kind === 'sigma' && drift > REBUILD_TWIST && !overlap.pending && overlap.strength > 0.9)
      this.#requestOverlap(overlap, positions, directionOf);
  }

  /** Asks a worker for the volume at these positions; updateLive() moves it from there. */
  #requestOverlap(overlap, positions, directionOf) {
    const { a, b, indexA, indexB, kind } = overlap;
    const generation = this.#overlapGeneration;
    const snapshot = overlapFrame(overlap, positions, directionOf, this.orbitalsByAtom);
    const oriented = (id, k) => {
      const orb = this.orbitalsByAtom.get(id)[k];
      const dir = directionOf(id, k);
      const size = Math.hypot(...orb.p);
      return dir ? { ...orb, p: dir.map(v => v * size) } : orb;
    };
    // σ: share each atom's surroundings out between its σ bonds (π volumes are left whole).
    const clip = kind === 'sigma' ? [...this.#sigmaPlanes(a, b, positions), ...this.#sigmaPlanes(b, a, positions)] : [];
    overlap.pending = true;
    this.workers.run('overlap', [oriented(a, indexA), [...positions.get(a)], oriented(b, indexB), [...positions.get(b)], undefined, clip])
      .then(result => {
        if (generation !== this.#overlapGeneration) return;
        overlap.pending = false;
        if (result) this.#showOverlap(overlap, result, snapshot);
      })
      .catch(error => console.error('overlap mesh failed', error));
  }

  /** Clip planes at atom `id` separating its σ bond to `towardId` from its other σ bonds. */
  #sigmaPlanes(id, towardId, positions) {
    const origin = [...positions.get(id)];
    const dirTo = nb => normalize(sub(positions.get(nb), origin));
    const others = (this.orbitalsByAtom.get(id) ?? [])
      .filter(o => o.role === 'sigma' && o.neighborId != null && o.neighborId !== towardId)
      .map(o => dirTo(o.neighborId));
    return sigmaClip(origin, dirTo(towardId), others);
  }

  #showOverlap(overlap, result, snapshot) {
    overlap.snapshot = snapshot;
    if (overlap.mesh) {
      overlap.mesh.geometry.dispose();
      overlap.mesh.geometry = fillGeometry(new THREE.BufferGeometry(), result);
      this.#follow(overlap); // the atoms may have moved on, or stand still with no further updates
      return;
    }
    const pi = overlap.kind === 'pi';
    const material = this.#material({
      color: pi ? ORBITAL_COLORS.piOverlap : ORBITAL_COLORS.sigmaOverlap,
      alpha: overlap.strength ?? 1, baseAlpha: 0.2, rimAlpha: 0.6, fade: pi ? this.fades.pi : this.fades.sigma,
      phaseColors: false,
    });
    const mesh = new THREE.Mesh(fillGeometry(new THREE.BufferGeometry(), result), material);
    mesh.matrixAutoUpdate = false;
    mesh.renderOrder = 2;
    mesh.raycast = () => {};
    mesh.userData.kind = overlap.kind;
    overlap.mesh = mesh;
    this.overlapGroup.add(mesh);
    this.#follow(overlap);
    this.#applyVisibility();
  }

  /* ---------------------------------------------------------------- shapes */

  /** Canonical form: same s/p mix with the p part along +z; plus the rotation to the real one. */
  #canonical(orb) {
    const b = Math.hypot(orb.p[0], orb.p[1], orb.p[2]);
    const canon = { n: orb.n, zeff: orb.zeff, s: orb.s, p: [0, 0, b] };
    const key = `${orb.n}|${orb.zeff.toFixed(4)}|${orb.s.toFixed(5)}|${b.toFixed(5)}|${this.settings.get('enclosed')}`;
    const quaternion = new THREE.Quaternion();
    if (b > 1e-9) quaternion.setFromUnitVectors(Z, new THREE.Vector3(orb.p[0] / b, orb.p[1] / b, orb.p[2] / b));
    return { canon, key, quaternion };
  }

  /** Shared (possibly still empty) geometry for an orbital's shape, and its rotation. */
  #shape(orb) {
    const { canon, key, quaternion } = this.#canonical(orb);
    let record = this.#shapes.get(key);
    if (!record) {
      const geometry = new THREE.BufferGeometry();
      record = {
        geometry,
        ready: this.workers.run('shape', [canon, this.settings.get('enclosed')])
          .then(result => fillGeometry(geometry, result))
          .catch(error => console.error('orbital mesh failed', error)),
      };
      this.#shapes.set(key, record);
    }
    return { record, quaternion };
  }

  #clearOverlaps() {
    this.#overlapGeneration++;
    this.#live = null;
    for (const { mesh } of this.#overlaps) {
      if (!mesh) continue;
      this.overlapGroup.remove(mesh);
      mesh.geometry.dispose();
      mesh.material.dispose();
    }
    this.#overlaps = [];
  }

  /* ---------------------------------------------------------------- items */

  #colorKey(orb) {
    if (orb.shell === 'core') return 'core';
    if (orb.role === 'empty') return orb.kind === 'p' ? 'pi' : 'sigma';
    if (orb.role) return orb.role;
    return orb.kind === 'p' ? `p${orb.axis}` : orb.kind;
  }

  #material({ phaseColors = true, ...options }) {
    const shared = phaseColors ? this.#shared : { ...this.#shared, uPhaseMode: { value: 0 } };
    return createOrbitalMaterial(shared, options);
  }

  #makeItem(group, orb, fade) {
    const { record: { geometry }, quaternion } = this.#shape(orb);
    const material = this.#material({
      color: ORBITAL_COLORS[this.#colorKey(orb)],
      alpha: OCCUPANCY_ALPHA[orb.electrons],
      baseAlpha: 0.07, rimAlpha: 0.55, fade,
    });
    const mesh = new THREE.Mesh(geometry, material);
    mesh.quaternion.copy(quaternion);
    mesh.raycast = () => {}; // orbitals are never picked
    mesh.renderOrder = 1;
    mesh.userData.orbital = orb;
    group.add(mesh);
    const item = { mesh, orb };
    mesh.visible = this.#isVisible(item);
    return item;
  }

  #isVisible({ orb, mesh }) {
    const s = this.settings;
    if (mesh.material.uniforms.uFade.value <= 0.001) return false;
    if (!s.get('showOrbitals')) return false;
    if (orb.role && s.get('bondsOnly')) return false; // in-molecule orbital: only the overlap volumes show
    if (orb.electrons === 0 && !s.get('showEmpty')) return false;
    if (orb.shell === 'core') return s.get('showCore');
    if (orb.kind === 's') return s.get('showS');
    if (orb.kind === 'p') return s.get('showP');
    return s.get('showS') || s.get('showP'); // hybrid
  }

  #add(atom) {
    const group = new THREE.Group();
    group.position.fromArray(atom.position);
    const atomic = atomicOrbitals(atom.symbol).map(orb => this.#makeItem(group, orb, this.fades.static));
    this.group.add(group);
    this.#atoms.set(atom.id, { group, symbol: atom.symbol, atomic, bonded: null });
  }

  #remove(id) {
    const entry = this.#atoms.get(id);
    if (!entry) return;
    for (const { mesh } of [...entry.atomic, ...(entry.bonded ?? [])]) mesh.material.dispose();
    this.group.remove(entry.group);
    this.#atoms.delete(id);
  }

  #applyVisibility() {
    const unbondedFade = this.settings.get('bondsOnly') ? this.fades.atomic : this.fades.static;
    for (const { atomic, bonded, unbonded } of this.#atoms.values()) {
      if (unbonded) for (const item of atomic) item.mesh.material.uniforms.uFade = unbondedFade;
      for (const item of [...atomic, ...(bonded ?? [])]) item.mesh.visible = this.#isVisible(item);
    }
    const show = this.settings.get('showOrbitals');
    for (const { mesh } of this.#overlaps) {
      if (mesh) mesh.visible = show && mesh.material.uniforms.uFade.value * mesh.material.uniforms.uAlpha.value > 0.001;
    }
  }

  /** New boundary level: recompute every shape; meshes keep their old shape until the new one arrives. */
  #rebuildAll() {
    const old = [...this.#shapes.values()];
    this.#shapes.clear();
    const ready = [];
    for (const entry of this.#atoms.values()) {
      for (const item of [...entry.atomic, ...(entry.bonded ?? [])]) {
        const { record } = this.#shape(item.orb); // same canonical orientation, so the rotation stays
        ready.push(record.ready.then(() => { item.mesh.geometry = record.geometry; }));
      }
    }
    Promise.all(ready).then(() => old.forEach(r => r.geometry.dispose()));
  }
}

/**
 * Coordinate frame of a bond: midpoint, length, axis u (a → b), a perpendicular e that turns with
 * the molecule, and the twist of end b relative to end a about u.
 */
function overlapFrame({ kind, a, b, indexA, indexB }, positions, directionOf, orbitalsByAtom) {
  const pa = positions.get(a), pb = positions.get(b);
  const u = normalize(sub(pb, pa)) ?? [1, 0, 0];
  const base = { mid: scale(add(pa, pb), 0.5), length: distance(pa, pb), u, twist: 0 };
  if (kind === 'pi') {
    const da = directionOf(a, indexA), db = directionOf(b, indexB);
    return { ...base, e: perpendicularPart(dot(da, db) < 0 ? sub(da, db) : add(da, db), u) ?? anyPerpendicular(u) };
  }
  // σ: the atom's other σ bonds show how the end is turned (without any, the volume is round).
  const side = (id, own) => {
    const orbitals = orbitalsByAtom.get(id);
    for (let k = 0; k < orbitals.length; k++) {
      if (k === own || orbitals[k].role !== 'sigma') continue;
      const dir = directionOf(id, k);
      const e = dir && Math.abs(dot(dir, u)) < 0.98 ? perpendicularPart(dir, u) : null;
      if (e) return e;
    }
    return null;
  };
  const ea = side(a, indexA), eb = side(b, indexB);
  const twist = ea && eb ? Math.atan2(dot(cross(ea, eb), u), dot(ea, eb)) : 0;
  return { ...base, e: ea ?? eb ?? anyPerpendicular(u), twist };
}

/** Matrix carrying a volume built in bond frame `from` to bond frame `to` (stretched along the bond). */
function carryMatrix(from, to) {
  const basis = ({ u, e }) => new THREE.Matrix4().makeBasis(new THREE.Vector3(...u), new THREE.Vector3(...e), new THREE.Vector3(...cross(u, e)));
  return new THREE.Matrix4().makeTranslation(...to.mid)
    .multiply(basis(to))
    .multiply(new THREE.Matrix4().makeScale(to.length / from.length, 1, 1))
    .multiply(basis(from).transpose())
    .multiply(new THREE.Matrix4().makeTranslation(...from.mid.map(v => -v)));
}

/** Copies a worker result ({positions, normals, indices, phases}) into a BufferGeometry. */
export function fillGeometry(geometry, { positions, normals, indices, phases }) {
  geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geometry.setAttribute('normal', new THREE.BufferAttribute(normals, 3));
  geometry.setAttribute('phase', new THREE.BufferAttribute(phases, 1));
  geometry.setIndex(new THREE.BufferAttribute(indices, 1));
  geometry.computeBoundingSphere();
  return geometry;
}

/** Small x/y/z axis marker in a chamber corner, colored like the p orbitals. */
export function createAxisGizmo([hx, hy, hz], length = 1.4) {
  const group = new THREE.Group();
  group.name = 'axis-gizmo';
  const origin = new THREE.Vector3(-hx + 0.4, 0.02, -hz + 0.4); // corner of the y = 0 work plane
  [['x', [1, 0, 0]], ['y', [0, 1, 0]], ['z', [0, 0, 1]]].forEach(([axis, dir]) => {
    const color = ORBITAL_COLORS[`p${axis}`];
    const d = new THREE.Vector3(...dir);
    group.add(new THREE.ArrowHelper(d, origin, length, color, 0.25, 0.14));
    const el = document.createElement('div');
    el.className = 'axis-label';
    el.style.color = color;
    el.textContent = axis;
    const label = new CSS2DObject(el);
    label.position.copy(origin).addScaledVector(d, length + 0.3);
    group.add(label);
  });
  return group;
}
