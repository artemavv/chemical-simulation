import { ChamberModel } from './core/model.js';
import { DisplaySettings } from './core/display.js';
import { Session } from './core/session.js';
import { getDemo } from './demos/registry.js';
import './demos/sigmaPi.js';
import { createScene } from './render/scene.js';
import { AtomViews } from './render/atomViews.js';
import { OrbitalSurfaces, createAxisGizmo } from './render/orbitalSurfaces.js';
import { BondPreview } from './render/bondPreview.js';
import { BondingSequence } from './render/bondingSequence.js';
import { Motion } from './render/motion.js';
import { setupPalette } from './ui/palette.js';
import { setupInteraction } from './ui/interaction.js';
import { setupPanel } from './ui/panel.js';
import { setupMotionPanel } from './ui/motionPanel.js';

const demo = getDemo('sigma-pi');
const viewportEl = document.getElementById('viewport');

const model = new ChamberModel({ halfExtents: demo.halfExtents, maxAtoms: demo.maxAtoms });
const sceneCtx = createScene(viewportEl, { halfExtents: demo.halfExtents });
const settings = new DisplaySettings();
const atomViews = new AtomViews(sceneCtx, model, settings);
const orbitals = new OrbitalSurfaces(sceneCtx, model, settings);
sceneCtx.scene.add(createAxisGizmo(demo.halfExtents));
const session = new Session(model);
const bondPreview = new BondPreview(sceneCtx, model, session);
const sequence = new BondingSequence({ sceneCtx, model, session, clouds: orbitals, captionEl: document.getElementById('stage-caption') });
const motion = new Motion({ sceneCtx, model, session, sequence, orbitals, bondPreview });
session.on('analysis', a => atomViews.setFlagged(new Set(a ? a.issues.flatMap(i => i.atomIds) : [])));

const toastEl = document.getElementById('toast');
let toastTimer;
function notify(message) {
  toastEl.textContent = message;
  toastEl.classList.add('visible');
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => toastEl.classList.remove('visible'), 3000);
}

setupPalette({ listEl: document.getElementById('palette-list'), viewportEl, sceneCtx, model, demo, notify });
setupInteraction({ sceneCtx, model, atomViews, notify });
setupPanel({ root: document.getElementById('panel'), model, settings, session, sceneCtx, demo });
setupMotionPanel({ root: document.getElementById('panel'), motion, model, session, notify });

// Handy for debugging from the browser console.
window.electronBonds = { model, settings, session, sequence, motion, sceneCtx, atomViews, orbitals };
