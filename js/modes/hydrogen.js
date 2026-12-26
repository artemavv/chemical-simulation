import * as THREE from 'three';
import { MoleculeModel } from '../core/moleculeModel.js';
import { DisplaySettings } from '../core/display.js';
import { getMolecule } from '../data/molecules.js';
import { MeshWorkers } from '../render/meshWorkers.js';
import { MoleculeViews } from '../render/moleculeViews.js';
import { HydrogenBondViews } from '../render/hydrogenBondViews.js';
import { IonArrowViews } from '../render/ionArrowViews.js';
import { MoleculeMotion } from '../render/moleculeMotion.js';
import { setupPalette } from '../ui/palette.js';
import { setupInteraction } from '../ui/interaction.js';
import { setupHydrogenPanel } from '../ui/hydrogenPanel.js';

/** Hydrogen-bond mode: whole water and ammonia molecules, and Na⁺ / Ca²⁺ ions, attract each other and form networks. */
export function setupHydrogen({ demo, sceneCtx, viewportEl, notify }) {
  const model = new MoleculeModel({ halfExtents: demo.halfExtents, maxMolecules: demo.maxMolecules });
  const settings = new DisplaySettings({
    showLonePairs: false, showOverlap: true, showSigma: false, showCharges: true, showSymbols: false, showLengths: false, realSizes: false,
  });
  const shared = {
    uPhaseMode: { value: 0 }, uOpacity: { value: settings.get('opacity') },
    uColorPos: { value: new THREE.Color() }, uColorNeg: { value: new THREE.Color() },
  };
  settings.on('changed', ({ key, value }) => { if (key === 'opacity') shared.uOpacity.value = value; });

  const workers = new MeshWorkers(1);
  const views = new MoleculeViews({ sceneCtx, model, settings, workers, shared });
  const motion = new MoleculeMotion({ sceneCtx, model, temperature: demo.startTemperature });
  const bondViews = new HydrogenBondViews({ sceneCtx, settings, workers, shared, getBonds: () => motion.bonds });
  new IonArrowViews({ sceneCtx, model, settings });
  model.on('changed', () => { if (model.count === 0) bondViews.clear(); });

  setupPalette({
    listEl: document.getElementById('molecule-list'), viewportEl, sceneCtx,
    tiles: demo.molecules.map(id => {
      const m = getMolecule(id);
      return { id, name: m.name, color: m.color, html: `
        <span class="tile-symbol">${m.formula}</span>
        <span class="tile-name">${m.name}</span>` };
    }),
    findFreeSpot: () => model.findFreeSpot(),
    add(id, position) {
      const molecule = position && model.add(id, position);
      if (molecule) model.select(molecule.id);
      else notify(model.isFull() ? `The chamber holds at most ${model.maxMolecules} molecules.` : 'There is no free place here.');
    },
  });
  setupInteraction({
    sceneCtx, notify,
    items: {
      noun: 'molecule',
      get selectedId() { return model.selectedId; },
      get meshes() { return views.meshes; },
      position: id => model.get(id).position,
      move: (id, p) => model.move(id, p),
      turn: (id, axis, angle) => model.turn(id, axis, angle),
      remove: id => model.remove(id),
      select: id => model.select(id),
      setHover: id => views.setHover(id),
      setHeld: id => motion.setHeld(id),
    },
  });
  setupHydrogenPanel({
    root: document.getElementById('hydrogen-panel'), captionEl: document.getElementById('hydrogen-caption'),
    model, settings, motion, sceneCtx, demo, notify,
  });
  return { model, settings, motion, sceneCtx, views, bondViews };
}
