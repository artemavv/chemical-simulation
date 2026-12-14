/**
 * Mouse and keyboard interaction in the 3D view:
 *  - left-drag an atom: move it in the horizontal (XZ) plane; its height y never changes
 *  - left-drag empty space: orbit the camera; right-drag: pan; wheel: zoom (OrbitControls)
 *  - click an atom: select it; click empty space: deselect
 *  - Delete / Backspace: remove the selected atom; Esc: deselect
 */
export function setupInteraction({ sceneCtx, model, atomViews, notify }) {
  const { THREE, controls, container } = sceneCtx;
  const canvas = sceneCtx.renderer.domElement;

  let drag = null;        // { id, y, offset | null, pointerId }
  let pressOnEmpty = null; // { x, y } — to tell a click from an orbit drag

  function pickAtom(clientX, clientY) {
    const hits = sceneCtx.rayFromClient(clientX, clientY).intersectObjects(atomViews.meshes, false);
    return hits.length ? { id: hits[0].object.userData.atomId, point: hits[0].point } : null;
  }

  // Capture phase on the container runs before OrbitControls' own listener on the canvas,
  // so it can switch orbiting off before the controls see the event.
  container.addEventListener('pointerdown', e => {
    if (e.button !== 0) return;
    const hit = pickAtom(e.clientX, e.clientY);
    if (!hit) {
      pressOnEmpty = { x: e.clientX, y: e.clientY };
      return;
    }
    const atom = model.getAtom(hit.id);
    const center = new THREE.Vector3().fromArray(atom.position);
    const y = atom.position[1];
    const onPlane = sceneCtx.pointOnHorizontalPlane(e.clientX, e.clientY, y);
    // offset null = camera is (almost) level with the plane: the atom stays put for this press,
    // and the camera must not orbit either, since the press started on an atom.
    drag = { id: hit.id, y, offset: onPlane ? center.sub(onPlane) : null, pointerId: e.pointerId };
    if (!onPlane) notify('Tilt the view to look down at the grid, then drag the atom across it.');
    controls.enabled = false;
    canvas.setPointerCapture(e.pointerId);
    model.select(hit.id);
    container.classList.add('dragging');
  }, { capture: true });

  canvas.addEventListener('pointermove', e => {
    if (drag && e.pointerId === drag.pointerId) {
      if (!drag.offset) return;
      const p = sceneCtx.pointOnHorizontalPlane(e.clientX, e.clientY, drag.y);
      if (p) model.moveAtom(drag.id, p.add(drag.offset).toArray(), { lockY: true });
      return;
    }
    if (e.buttons === 0) {
      const hit = pickAtom(e.clientX, e.clientY);
      atomViews.setHover(hit?.id ?? null);
      container.classList.toggle('over-atom', !!hit);
    }
  });

  function endDrag(e) {
    if (drag && e.pointerId === drag.pointerId) {
      drag = null;
      controls.enabled = true;
      container.classList.remove('dragging');
    }
    if (pressOnEmpty && e.type === 'pointerup') {
      const moved = Math.hypot(e.clientX - pressOnEmpty.x, e.clientY - pressOnEmpty.y);
      if (moved < 4) model.select(null);
    }
    pressOnEmpty = null;
  }
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('pointerleave', () => {
    if (!drag) { atomViews.setHover(null); container.classList.remove('over-atom'); }
  });

  window.addEventListener('keydown', e => {
    if (e.target instanceof HTMLInputElement || e.target instanceof HTMLTextAreaElement) return;
    if ((e.key === 'Delete' || e.key === 'Backspace') && model.selectedId != null) {
      e.preventDefault();
      model.removeAtom(model.selectedId);
    } else if (e.key === 'Escape') {
      model.select(null);
    }
  });
}
