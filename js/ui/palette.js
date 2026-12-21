const MIME = 'application/x-chamber-item';

/**
 * Palette of things that can go into the chamber (atoms or molecules). They are added by dragging
 * a tile into the 3D view (dropped onto the horizontal y = 0 work plane) or by clicking it.
 *
 * @param sceneCtx  scene layer of the mode; drops are ignored while it is inactive
 * @param tiles     [{ id, name, color, html }]
 * @param findFreeSpot  (id) → position for click-to-add, or null
 * @param add       (id, position) → adds the item (and reports problems itself)
 */
export function setupPalette({ listEl, viewportEl, sceneCtx, tiles, findFreeSpot, add }) {
  for (const { id, name, color, html } of tiles) {
    const tile = document.createElement('button');
    tile.type = 'button';
    tile.className = 'element-tile';
    tile.draggable = true;
    tile.style.setProperty('--el-color', color);
    tile.title = `${name} — drag into the chamber or click to add`;
    tile.innerHTML = html;

    tile.addEventListener('dragstart', e => {
      e.dataTransfer.setData(MIME, id);
      e.dataTransfer.setData('text/plain', id);
      e.dataTransfer.effectAllowed = 'copy';
      viewportEl.classList.add('drop-ready');
    });
    tile.addEventListener('dragend', () => viewportEl.classList.remove('drop-ready', 'drop-over'));
    tile.addEventListener('click', () => add(id, findFreeSpot(id)));
    listEl.appendChild(tile);
  }

  viewportEl.addEventListener('dragover', e => {
    if (!sceneCtx.active || !e.dataTransfer.types.includes(MIME)) return;
    e.preventDefault();
    e.dataTransfer.dropEffect = 'copy';
    viewportEl.classList.add('drop-over');
  });
  viewportEl.addEventListener('dragleave', e => {
    if (!viewportEl.contains(e.relatedTarget)) viewportEl.classList.remove('drop-over');
  });
  viewportEl.addEventListener('drop', e => {
    if (!sceneCtx.active) return;
    const id = e.dataTransfer.getData(MIME);
    viewportEl.classList.remove('drop-ready', 'drop-over');
    if (!id) return;
    e.preventDefault();
    const hit = sceneCtx.pointOnHorizontalPlane(e.clientX, e.clientY, 0);
    add(id, hit ? hit.toArray() : findFreeSpot(id));
  });
}
