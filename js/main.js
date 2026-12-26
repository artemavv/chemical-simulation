import { getDemo, listDemos } from './demos/registry.js';
import './demos/sigmaPi.js';
import './demos/hydrogen.js';
import './demos/proteins.js';
import './demos/dissolving.js';
import { createScene, createLayer } from './render/scene.js';
import { createAxisGizmo } from './render/orbitalSurfaces.js';
import { setupSigmaPi } from './modes/sigmaPi.js';
import { setupHydrogen } from './modes/hydrogen.js';
import { setupProteins } from './modes/proteins.js';
import { setupDissolving } from './modes/dissolving.js';

const SETUP = { 'sigma-pi': setupSigmaPi, hydrogen: setupHydrogen, proteins: setupProteins, dissolving: setupDissolving };
const RENAMED = { 'alpha-helix': 'proteins' }; // old addresses still work
const DEFAULT_MODE = 'sigma-pi';

const viewportEl = document.getElementById('viewport');
const sceneCtx = createScene(viewportEl);

const toastEl = document.getElementById('toast');
let toastTimer;
function notify(message) {
  toastEl.textContent = message;
  toastEl.classList.add('visible');
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => toastEl.classList.remove('visible'), 3000);
}

/* ---- simulation modes: each has its own chamber, contents, palette and panel; set up on first use ---- */
const modes = new Map();
const switcher = document.getElementById('mode-switch');

function showMode(id) {
  if (!modes.has(id)) {
    const demo = getDemo(id);
    const layer = createLayer(sceneCtx, demo);
    const gizmo = size => createAxisGizmo(size, { onFloor: demo.workPlane === false });
    let axes = gizmo(demo.halfExtents);
    layer.scene.add(axes);
    const setChamber = layer.setChamber;
    layer.setChamber = size => { // a mode may change its chamber: the axes move along
      setChamber(size);
      layer.scene.remove(axes);
      axes.traverse(o => o.element?.remove()); // axis labels are DOM elements: the label renderer leaves them behind
      layer.scene.add((axes = gizmo(size)));
    };
    modes.set(id, SETUP[id]({ demo, sceneCtx: layer, viewportEl, notify }));
  }
  // A hidden mode stands still. Leave the old mode first, so it saves its own camera view.
  for (const [key, mode] of modes) if (key !== id) mode.sceneCtx.active = false;
  modes.get(id).sceneCtx.active = true;
  document.body.dataset.mode = id;
  document.title = `Electron Bonds — ${getDemo(id).title}`;
  toastEl.classList.remove('visible');
  viewportEl.classList.remove('over-atom');
  for (const input of switcher.querySelectorAll('input')) input.checked = input.value === id;
  window.electronBonds = { ...modes.get(id), modes }; // handy for debugging from the browser console
}

for (const demo of listDemos()) {
  const label = document.createElement('label');
  label.innerHTML = `<input type="radio" name="mode" value="${demo.id}"><span>${demo.title}</span>`;
  label.firstChild.addEventListener('change', () => { location.hash = demo.id; });
  switcher.append(label);
}

/** The mode is kept in the address (#hydrogen), so it can be linked to and survives a reload. */
const modeFromAddress = () => {
  const id = RENAMED[location.hash.slice(1)] ?? location.hash.slice(1);
  return id in SETUP ? id : DEFAULT_MODE;
};
window.addEventListener('hashchange', () => showMode(modeFromAddress()));
showMode(modeFromAddress());
