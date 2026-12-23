import { ChamberModel } from '../core/model.js';
import { DisplaySettings } from '../core/display.js';
import { Session } from '../core/session.js';
import { getElement } from '../data/elements.js';
import { AtomViews } from '../render/atomViews.js';
import { OrbitalSurfaces } from '../render/orbitalSurfaces.js';
import { BondPreview } from '../render/bondPreview.js';
import { BondingSequence } from '../render/bondingSequence.js';
import { Motion } from '../render/motion.js';
import { setupPalette } from '../ui/palette.js';
import { setupInteraction } from '../ui/interaction.js';
import { setupPanel } from '../ui/panel.js';
import { setupMotionPanel } from '../ui/motionPanel.js';

/** σ/π mode: atoms are placed, Start bonds them and shows how their orbitals overlap. */
export function setupSigmaPi({ demo, sceneCtx, viewportEl, notify }) {
  const root = document.getElementById('panel');
  const model = new ChamberModel({ halfExtents: demo.halfExtents, maxAtoms: demo.maxAtoms });
  const settings = new DisplaySettings();
  const atomViews = new AtomViews(sceneCtx, model, settings);
  const orbitals = new OrbitalSurfaces(sceneCtx, model, settings);
  const session = new Session(model);
  const bondPreview = new BondPreview(sceneCtx, model, session);
  const sequence = new BondingSequence({ sceneCtx, model, session, clouds: orbitals, captionEl: document.getElementById('stage-caption') });
  const motion = new Motion({ sceneCtx, model, session, sequence, orbitals, bondPreview });
  session.on('analysis', a => atomViews.setFlagged(new Set(a ? a.issues.flatMap(i => i.atomIds) : [])));

  setupPalette({
    listEl: document.getElementById('palette-list'), viewportEl, sceneCtx,
    tiles: demo.elements.map(symbol => {
      const el = getElement(symbol);
      return { id: symbol, name: el.name, color: el.color, html: `
        <span class="tile-z">${el.Z}</span>
        <span class="tile-symbol">${el.symbol}</span>
        <span class="tile-name">${el.name}</span>
        <span class="tile-en">${el.electronegativity ?? '—'}</span>` };
    }),
    findFreeSpot: symbol => model.findFreeSpot(symbol),
    add(symbol, position) {
      const atom = model.addAtom(symbol, position, { lockY: true });
      if (atom) model.select(atom.id);
      else notify(`The chamber holds at most ${model.maxAtoms} atoms.`);
    },
  });
  setupInteraction({
    sceneCtx, notify,
    items: {
      noun: 'atom',
      get selectedId() { return model.selectedId; },
      get meshes() { return atomViews.meshes; },
      position: id => model.getAtom(id).position,
      move: (id, p) => model.moveAtom(id, p, { lockY: true }),
      remove: id => model.removeAtom(id),
      select: id => model.select(id),
      setHover: id => atomViews.setHover(id),
    },
  });
  setupPanel({ root, model, settings, session, sceneCtx, demo });
  setupMotionPanel({ root, motion, model, session, notify });

  // The chamber does not open empty: the student can press Start right away.
  const start = demo.presets.find(p => p.id === demo.startPreset);
  for (const a of start?.atoms ?? []) model.addAtom(a.symbol, a.position, { lockY: true });
  return { model, settings, session, sequence, motion, sceneCtx, atomViews, orbitals };
}
