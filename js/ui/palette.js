import { getElement } from '../data/elements.js';

const MIME = 'application/x-element';

/**
 * Element palette. Atoms are added by dragging a tile into the 3D view
 * (dropped on the camera-facing plane through the chamber center) or by clicking a tile.
 */
export function setupPalette({ listEl, viewportEl, sceneCtx, model, demo, notify }) {
  const { THREE } = sceneCtx;

  for (const symbol of demo.elements) {
    const el = getElement(symbol);
    const tile = document.createElement('button');
    tile.type = 'button';
    tile.className = 'element-tile';
    tile.draggable = true;
    tile.style.setProperty('--el-color', el.color);
    tile.title = `${el.name} — drag into the chamber or click to add`;
    tile.innerHTML = `
      <span class="tile-z">${el.Z}</span>
      <span class="tile-symbol">${el.symbol}</span>
      <span class="tile-name">${el.name}</span>
      <span class="tile-en">${el.electronegativity ?? '—'}</span>`;

    tile.addEventListener('dragstart', e => {
      e.dataTransfer.setData(MIME, symbol);
      e.dataTransfer.setData('text/plain', symbol);
      e.dataTransfer.effectAllowed = 'copy';
      viewportEl.classList.add('drop-ready');
    });
    tile.addEventListener('dragend', () => viewportEl.classList.remove('drop-ready', 'drop-over'));
    tile.addEventListener('click', () => add(symbol, model.findFreeSpot(symbol)));
    listEl.appendChild(tile);
  }

  viewportEl.addEventListener('dragover', e => {
    if (!e.dataTransfer.types.includes(MIME)) return;
    e.preventDefault();
    e.dataTransfer.dropEffect = 'copy';
    viewportEl.classList.add('drop-over');
  });
  viewportEl.addEventListener('dragleave', e => {
    if (!viewportEl.contains(e.relatedTarget)) viewportEl.classList.remove('drop-over');
  });
  viewportEl.addEventListener('drop', e => {
    const symbol = e.dataTransfer.getData(MIME);
    viewportEl.classList.remove('drop-ready', 'drop-over');
    if (!symbol) return;
    e.preventDefault();
    const plane = sceneCtx.cameraFacingPlane(new THREE.Vector3(0, 0, 0));
    const hit = sceneCtx.rayFromClient(e.clientX, e.clientY).ray.intersectPlane(plane, new THREE.Vector3());
    add(symbol, hit ? hit.toArray() : model.findFreeSpot(symbol));
  });

  function add(symbol, position) {
    const atom = model.addAtom(symbol, position);
    if (!atom) {
      notify(`The chamber holds at most ${model.maxAtoms} atoms.`);
      return;
    }
    model.select(atom.id);
  }
}
