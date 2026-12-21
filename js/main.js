import { getDemo, listDemos } from './demos/registry.js';
import './demos/sigmaPi.js';
import './demos/hydrogen.js';
import { createScene, createLayer } from './render/scene.js';
import { createAxisGizmo } from './render/orbitalSurfaces.js';
import { setupSigmaPi } from './modes/sigmaPi.js';
import { setupHydrogen } from './modes/hydrogen.js';

const SETUP = { 'sigma-pi': setupSigmaPi, hydrogen: setupHydrogen };
const DEFAULT_MODE = 'sigma-pi';

const viewportEl = document.getElementById('viewport');
const { halfExtents } = getDemo(DEFAULT_MODE); // both modes use the same chamber
const sceneCtx = createScene(viewportEl, { halfExtents });
sceneCtx.scene.add(createAxisGizmo(halfExtents));

const toastEl = document.getElementById('toast');
let toastTimer;
function notify(message) {
  toastEl.textContent = message;
  toastEl.classList.add('visible');
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => toastEl.classList.remove('visible'), 3000);
}

/* ---- simulation modes: each has its own chamber contents, palette and panel; set up on first use ---- */
const modes = new Map();
const switcher = document.getElementById('mode-switch');

function showMode(id) {
  if (!modes.has(id)) {
    const layer = createLayer(sceneCtx);
    modes.set(id, SETUP[id]({ demo: getDemo(id), sceneCtx: layer, viewportEl, notify }));
  }
  for (const [key, mode] of modes) mode.sceneCtx.active = key === id; // a hidden mode stands still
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
  const id = location.hash.slice(1);
  return id in SETUP ? id : DEFAULT_MODE;
};
window.addEventListener('hashchange', () => showMode(modeFromAddress()));
showMode(modeFromAddress());
