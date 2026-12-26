import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { CSS2DRenderer } from 'three/addons/renderers/CSS2DRenderer.js';

/** Camera position that frames a chamber of the given size (the reference chamber is 7 × 5 × 5 Å). */
function homePositionFor([hx]) {
  return new THREE.Vector3(8, 6.5, 19).multiplyScalar(Math.max(1, hx / 7));
}

/**
 * Creates the renderer, camera and orbit controls. Each mode adds its own chamber (createLayer).
 * 1 scene unit = 1 Å.
 */
export function createScene(container) {
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.domElement.classList.add('gl-canvas');
  container.appendChild(renderer.domElement);

  const labelRenderer = new CSS2DRenderer();
  labelRenderer.domElement.classList.add('label-layer');
  container.appendChild(labelRenderer.domElement);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(40, 1, 0.1, 200);
  camera.position.copy(homePositionFor([7]));

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;
  controls.minDistance = 4;
  controls.maxDistance = 45;
  controls.target.set(0, 0, 0);

  scene.add(new THREE.HemisphereLight(0xdde8ff, 0x202030, 1.4));
  const key = new THREE.DirectionalLight(0xffffff, 2.2);
  key.position.set(6, 10, 8);
  scene.add(key);
  const rim = new THREE.DirectionalLight(0x88aaff, 0.8);
  rim.position.set(-8, -4, -6);
  scene.add(rim);

  function resize() {
    const { clientWidth: w, clientHeight: h } = container;
    if (w === 0 || h === 0) return;
    renderer.setSize(w, h);
    labelRenderer.setSize(w, h);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
  }
  new ResizeObserver(resize).observe(container);
  resize();

  const frameCallbacks = new Set();
  const clock = new THREE.Clock();
  renderer.setAnimationLoop(() => {
    const dt = Math.min(clock.getDelta(), 0.05);
    for (const fn of frameCallbacks) fn(dt);
    controls.update();
    renderer.render(scene, camera);
    labelRenderer.render(scene, camera);
  });

  const raycaster = new THREE.Raycaster();
  const ndc = new THREE.Vector2();

  return {
    THREE,
    scene,
    camera,
    renderer,
    controls,
    container,
    onFrame(fn) { frameCallbacks.add(fn); return () => frameCallbacks.delete(fn); },

    /** Ray from the camera through a client (pixel) position. */
    rayFromClient(clientX, clientY) {
      const rect = renderer.domElement.getBoundingClientRect();
      ndc.set(((clientX - rect.left) / rect.width) * 2 - 1, -((clientY - rect.top) / rect.height) * 2 + 1);
      raycaster.setFromCamera(ndc, camera);
      return raycaster;
    },

    /**
     * Point where the mouse ray hits the horizontal (XZ) plane at height y, or null when the
     * ray misses it or grazes it so flatly that the hit point would jump far away.
     */
    pointOnHorizontalPlane(clientX, clientY, y = 0) {
      const { ray } = this.rayFromClient(clientX, clientY);
      if (Math.abs(ray.direction.y) < 0.03) return null;
      const plane = new THREE.Plane(new THREE.Vector3(0, 1, 0), -y);
      const hit = ray.intersectPlane(plane, new THREE.Vector3());
      if (hit) hit.y = y; // exact height, no rounding noise
      return hit;
    },
  };
}

/**
 * A view of the scene for one mode, with its own chamber: objects added to its `scene` are only
 * shown, and its onFrame callbacks only run, while the layer is active. Renderer and camera are
 * shared; each layer remembers where the camera was when it was left and puts it back.
 * @param workPlane  draw the y = 0 grid on which atoms are placed
 */
export function createLayer(sceneCtx, { halfExtents, workPlane = true }) {
  const { camera, controls } = sceneCtx;
  const group = new THREE.Group();
  group.visible = false;
  let chamber = createChamber(halfExtents, workPlane);
  group.add(chamber);
  sceneCtx.scene.add(group);
  let home = homePositionFor(halfExtents);
  let saved = null; // camera when the layer was last left
  const view = (position, target) => {
    camera.position.copy(position);
    controls.target.copy(target);
    controls.update();
  };
  return {
    ...sceneCtx,
    scene: group,
    get active() { return group.visible; },
    set active(on) {
      if (on === group.visible) return;
      if (!on) saved = { position: camera.position.clone(), target: controls.target.clone() };
      group.visible = on;
      if (on) view(saved?.position ?? home, saved?.target ?? new THREE.Vector3());
    },
    resetView: () => view(home, new THREE.Vector3()),
    /** Replaces the chamber with one of another size (and the home view with one that frames it). */
    setChamber(size) {
      group.remove(chamber);
      chamber.traverse(o => { o.geometry?.dispose(); o.material?.dispose(); });
      chamber = createChamber(size, workPlane);
      group.add(chamber);
      home = homePositionFor(size);
    },
    onFrame: fn => sceneCtx.onFrame(dt => { if (group.visible) fn(dt); }),
  };
}

function createChamber([hx, hy, hz], workPlane) {
  const group = new THREE.Group();
  group.name = 'chamber';

  const box = new THREE.BoxGeometry(hx * 2, hy * 2, hz * 2);
  const edges = new THREE.LineSegments(
    new THREE.EdgesGeometry(box),
    new THREE.LineBasicMaterial({ color: 0x6f8fc8, transparent: true, opacity: 0.55 }),
  );
  group.add(edges);

  // Faint inner walls (back faces only, so the near walls never hide the atoms).
  const walls = new THREE.Mesh(
    box,
    new THREE.MeshBasicMaterial({ color: 0x3a5a9a, transparent: true, opacity: 0.06, side: THREE.BackSide, depthWrite: false }),
  );
  group.add(walls);

  if (!workPlane) return group;
  // Work-plane grid (1 Å spacing) at y = 0: atoms are placed and dragged in this XZ plane.
  const size = hx * 2;
  const grid = new THREE.GridHelper(size, size, 0x4d6aa8, 0x2a3a60);
  grid.scale.z = hz / hx;
  grid.position.y = 0;
  grid.material.transparent = true;
  grid.material.opacity = 0.5;
  group.add(grid);

  return group;
}
