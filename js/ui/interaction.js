const TURN_SPEED = 0.01; // radians per pixel

/**
 * Mouse and keyboard interaction in the 3D view, for atoms or whole molecules ("items"):
 *  - left-drag an item: move it in the horizontal (XZ) plane; its height y never changes
 *  - Shift + left-drag an item: turn it (only if `items.turn` is given)
 *  - left-drag empty space: orbit the camera; right-drag: pan; wheel: zoom (OrbitControls)
 *  - click an item: select it; click empty space: deselect
 *  - Delete / Backspace: remove the selected item; Esc: deselect
 *
 * @param sceneCtx  scene layer of the mode; nothing happens while it is inactive
 * @param items     { noun, selectedId, meshes (userData.itemId), position(id), move(id, p), remove(id),
 *                    select(id), setHover(id), turn?(id, axis, angle), setHeld?(id | null) }
 */
export function setupInteraction({ sceneCtx, items, notify }) {
  const { THREE, controls, container } = sceneCtx;
  const canvas = sceneCtx.renderer.domElement;

  let drag = null;        // { id, y, offset | null, pointerId, turn: { x, y } | null }
  let pressOnEmpty = null; // { x, y } — to tell a click from an orbit drag

  function pick(clientX, clientY) {
    const hits = sceneCtx.rayFromClient(clientX, clientY).intersectObjects(items.meshes, false);
    return hits.length ? { id: hits[0].object.userData.itemId } : null;
  }

  // Capture phase on the container runs before OrbitControls' own listener on the canvas,
  // so it can switch orbiting off before the controls see the event.
  container.addEventListener('pointerdown', e => {
    if (e.button !== 0 || !sceneCtx.active) return;
    const hit = pick(e.clientX, e.clientY);
    if (!hit) {
      pressOnEmpty = { x: e.clientX, y: e.clientY };
      return;
    }
    const center = new THREE.Vector3().fromArray(items.position(hit.id));
    const y = center.y;
    const turn = e.shiftKey && items.turn ? { x: e.clientX, y: e.clientY } : null;
    const onPlane = sceneCtx.pointOnHorizontalPlane(e.clientX, e.clientY, y);
    // offset null = camera is (almost) level with the plane: the item stays put for this press,
    // and the camera must not orbit either, since the press started on an item.
    drag = { id: hit.id, y, offset: onPlane ? center.sub(onPlane) : null, pointerId: e.pointerId, turn };
    if (!onPlane && !turn) notify(`Tilt the view to look down at the grid, then drag the ${items.noun} across it.`);
    items.setHeld?.(hit.id);
    controls.enabled = false;
    canvas.setPointerCapture(e.pointerId);
    items.select(hit.id);
    container.classList.add('dragging');
  }, { capture: true });

  canvas.addEventListener('pointermove', e => {
    if (!sceneCtx.active) return;
    if (drag && e.pointerId === drag.pointerId) {
      if (drag.turn) return turnItem(e);
      if (!drag.offset) return;
      const p = sceneCtx.pointOnHorizontalPlane(e.clientX, e.clientY, drag.y);
      if (p) items.move(drag.id, p.add(drag.offset).toArray());
      return;
    }
    if (e.buttons === 0) {
      const hit = pick(e.clientX, e.clientY);
      items.setHover(hit?.id ?? null);
      container.classList.toggle('over-atom', !!hit);
    }
  });

  /** Turns the item with the mouse: sideways about the view's up axis, up/down about its right axis. */
  function turnItem(e) {
    const axis = k => new THREE.Vector3().setFromMatrixColumn(sceneCtx.camera.matrixWorld, k).toArray();
    const dx = e.clientX - drag.turn.x, dy = e.clientY - drag.turn.y;
    drag.turn = { x: e.clientX, y: e.clientY };
    if (dx) items.turn(drag.id, axis(1), dx * TURN_SPEED);
    if (dy) items.turn(drag.id, axis(0), dy * TURN_SPEED);
  }

  function endDrag(e) {
    if (drag && e.pointerId === drag.pointerId) {
      drag = null;
      items.setHeld?.(null);
      controls.enabled = true;
      container.classList.remove('dragging');
    }
    if (pressOnEmpty && e.type === 'pointerup') {
      const moved = Math.hypot(e.clientX - pressOnEmpty.x, e.clientY - pressOnEmpty.y);
      if (moved < 4) items.select(null);
    }
    pressOnEmpty = null;
  }
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('pointerleave', () => {
    if (!drag) { items.setHover(null); container.classList.remove('over-atom'); }
  });

  window.addEventListener('keydown', e => {
    if (!sceneCtx.active) return;
    if (e.target instanceof HTMLInputElement || e.target instanceof HTMLTextAreaElement) return;
    if ((e.key === 'Delete' || e.key === 'Backspace') && items.selectedId != null) {
      e.preventDefault();
      items.remove(items.selectedId);
    } else if (e.key === 'Escape') {
      items.select(null);
    }
  });
}
