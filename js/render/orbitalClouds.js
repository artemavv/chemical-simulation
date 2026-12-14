import * as THREE from 'three';
import { CSS2DObject } from 'three/addons/renderers/CSS2DRenderer.js';
import { atomicOrbitals, sampleOrbital, hashString, density } from '../chem/orbitals.js';

/**
 * Colors for 'type' mode. p orbitals follow the x/y/z = red/green/blue axis convention.
 * Yellow (σ) and magenta (π) are reserved for overlap areas (M4).
 */
export const ORBITAL_COLORS = {
  s: '#38bdf8',
  px: '#f87171',
  py: '#4ade80',
  pz: '#6d8bff',
  core: '#94a3b8',
  phasePositive: '#4f8dff',
  phaseNegative: '#ff6b4a',
};

const GHOST_FRACTION = 0.3;   // point count of an empty orbital relative to a full one
const GHOST_ALPHA = 0.35;
const BASE_ALPHA = 0.6;
const POINT_SIZE = 0.05;      // Å (world size; clamped in pixels by the shader)
const ENCLOSED = 0.85;        // draw the densest region holding 85% of the probability

const vertexShader = /* glsl */ `
  uniform float uSize;
  uniform float uScale;
  attribute float phase;
  attribute float weight;
  varying float vPhase;
  varying float vWeight;
  void main() {
    vec4 mv = modelViewMatrix * vec4(position, 1.0);
    gl_PointSize = clamp(uSize * uScale / -mv.z, 1.5, 8.0);
    gl_Position = projectionMatrix * mv;
    vPhase = phase;
    vWeight = weight;
  }`;

const fragmentShader = /* glsl */ `
  uniform vec3 uColor;
  uniform vec3 uColorPos;
  uniform vec3 uColorNeg;
  uniform float uPhaseMode;
  uniform float uAlpha;
  uniform float uBrightness;
  varying float vPhase;
  varying float vWeight;
  void main() {
    vec2 c = gl_PointCoord - 0.5;
    float d2 = dot(c, c) * 4.0;
    if (d2 > 1.0) discard;
    vec3 color = uPhaseMode > 0.5 ? (vPhase >= 0.0 ? uColorPos : uColorNeg) : uColor;
    gl_FragColor = vec4(color, exp(-3.0 * d2) * uAlpha * uBrightness * (0.15 + 0.85 * vWeight));
  }`;

/**
 * Per-point brightness weight from the local density, so lobe centers glow and edges fade.
 * Linear in |ψ|²/max, so the densest parts of each lobe stand out.
 */
function densityWeights(orb, positions) {
  const n = positions.length / 3;
  const w = new Float32Array(n);
  let max = 0;
  for (let i = 0; i < n; i++) {
    w[i] = density(orb, positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]);
    if (w[i] > max) max = w[i];
  }
  for (let i = 0; i < n; i++) w[i] = w[i] / max;
  return w;
}

/**
 * Fuzzy electron clouds around every atom: one THREE.Points per orbital, sampled from |ψ|².
 * Point count is proportional to occupancy (2 e⁻ = full, 1 e⁻ = half, empty = faint ghost).
 * Atoms of the same element share geometry.
 */
export class OrbitalClouds {
  #atoms = new Map();       // atomId -> { group, items: [{ points, orb }] }
  #geometries = new Map();  // `${symbol}|${orbId}|${count}` -> BufferGeometry
  #materials = new Map();   // `${colorKey}|${ghost}` -> ShaderMaterial
  #shared;

  constructor(sceneCtx, model, settings) {
    this.sceneCtx = sceneCtx;
    this.model = model;
    this.settings = settings;
    this.group = new THREE.Group();
    this.group.name = 'orbital-clouds';
    sceneCtx.scene.add(this.group);

    this.#shared = {
      uSize: { value: POINT_SIZE },
      uScale: { value: 1 },
      uPhaseMode: { value: settings.get('colorMode') === 'phase' ? 1 : 0 },
      uBrightness: { value: settings.get('brightness') },
      uColorPos: { value: new THREE.Color(ORBITAL_COLORS.phasePositive) },
      uColorNeg: { value: new THREE.Color(ORBITAL_COLORS.phaseNegative) },
    };

    const size = new THREE.Vector2();
    sceneCtx.onFrame(() => {
      sceneCtx.renderer.getDrawingBufferSize(size);
      const fov = THREE.MathUtils.degToRad(sceneCtx.camera.fov);
      this.#shared.uScale.value = size.y / (2 * Math.tan(fov / 2));
    });

    for (const atom of model.atoms) this.#add(atom);
    model.on('atom-added', atom => this.#add(atom));
    model.on('atom-moved', atom => this.#atoms.get(atom.id)?.group.position.fromArray(atom.position));
    model.on('atom-removed', atom => this.#remove(atom.id));
    model.on('cleared', () => { for (const id of [...this.#atoms.keys()]) this.#remove(id); });

    let rebuildTimer;
    settings.on('changed', ({ key, value }) => {
      if (key === 'colorMode') this.#shared.uPhaseMode.value = value === 'phase' ? 1 : 0;
      else if (key === 'brightness') this.#shared.uBrightness.value = value;
      else if (key === 'density') {
        clearTimeout(rebuildTimer);
        rebuildTimer = setTimeout(() => this.#rebuildAll(), 120);
      } else this.#applyVisibility();
    });
  }

  #pointCount(orb) {
    const full = this.settings.get('density');
    return Math.round(orb.electrons > 0 ? (full * orb.electrons) / 2 : full * GHOST_FRACTION);
  }

  #geometry(symbol, orb) {
    const count = this.#pointCount(orb);
    const key = `${symbol}|${orb.id}|${count}`;
    let geometry = this.#geometries.get(key);
    if (!geometry) {
      const { positions, phases } = sampleOrbital(orb, count, hashString(key), { enclosed: ENCLOSED });
      geometry = new THREE.BufferGeometry();
      geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
      geometry.setAttribute('phase', new THREE.BufferAttribute(phases, 1));
      geometry.setAttribute('weight', new THREE.BufferAttribute(densityWeights(orb, positions), 1));
      geometry.boundingSphere = new THREE.Sphere(new THREE.Vector3(), 12);
      this.#geometries.set(key, geometry);
    }
    return geometry;
  }

  #material(orb) {
    const colorKey = orb.shell === 'core' ? 'core' : orb.kind === 'p' ? `p${orb.axis}` : orb.kind;
    const ghost = orb.electrons === 0;
    const key = `${colorKey}|${ghost}`;
    let material = this.#materials.get(key);
    if (!material) {
      material = new THREE.ShaderMaterial({
        uniforms: {
          ...this.#shared,
          uColor: { value: new THREE.Color(ORBITAL_COLORS[colorKey]) },
          uAlpha: { value: BASE_ALPHA * (ghost ? GHOST_ALPHA : 1) },
        },
        vertexShader,
        fragmentShader,
        transparent: true,
        depthWrite: false,
        blending: THREE.AdditiveBlending,
      });
      this.#materials.set(key, material);
    }
    return material;
  }

  #isVisible(orb) {
    const s = this.settings;
    if (!s.get('showOrbitals')) return false;
    if (orb.electrons === 0 && !s.get('showEmpty')) return false;
    if (orb.shell === 'core') return s.get('showCore');
    return orb.kind === 's' ? s.get('showS') : s.get('showP');
  }

  #add(atom) {
    const group = new THREE.Group();
    group.position.fromArray(atom.position);
    const items = atomicOrbitals(atom.symbol).map(orb => {
      const points = new THREE.Points(this.#geometry(atom.symbol, orb), this.#material(orb));
      points.raycast = () => {}; // clouds are never picked
      points.visible = this.#isVisible(orb);
      points.userData.orbital = orb;
      group.add(points);
      return { points, orb };
    });
    this.group.add(group);
    this.#atoms.set(atom.id, { group, symbol: atom.symbol, items });
  }

  #remove(id) {
    const entry = this.#atoms.get(id);
    if (!entry) return;
    this.group.remove(entry.group);
    this.#atoms.delete(id);
  }

  #applyVisibility() {
    for (const { items } of this.#atoms.values())
      for (const { points, orb } of items) points.visible = this.#isVisible(orb);
  }

  #rebuildAll() {
    for (const g of this.#geometries.values()) g.dispose();
    this.#geometries.clear();
    for (const { symbol, items } of this.#atoms.values())
      for (const { points, orb } of items) points.geometry = this.#geometry(symbol, orb);
  }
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
