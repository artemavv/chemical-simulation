import { getElement, ELEMENTS } from '../data/elements.js';

/** Right-hand control panel: actions, display options, chamber summary, atom info card. */
export function setupPanel({ root, model, atomViews, sceneCtx, demo }) {
  const $ = sel => root.querySelector(sel);

  document.getElementById('demo-title').textContent = demo.title;
  $('#demo-description').textContent = demo.description;

  $('#btn-start').addEventListener('click', () => { /* bond formation: milestone M4 */ });
  $('#btn-reset').addEventListener('click', () => model.clear());
  $('#btn-view').addEventListener('click', () => sceneCtx.resetView());

  for (const input of root.querySelectorAll('input[name="size-mode"]')) {
    input.checked = input.value === atomViews.sizeMode;
    input.addEventListener('change', () => input.checked && atomViews.setSizeMode(input.value));
  }

  const summaryEl = $('#chamber-summary');
  const cardEl = $('#atom-card');

  function renderSummary() {
    const atoms = model.atoms;
    if (atoms.length === 0) {
      summaryEl.innerHTML = '<p class="muted">The chamber is empty. Drag atoms from the palette on the left.</p>';
      return;
    }
    const counts = {};
    for (const a of atoms) counts[a.symbol] = (counts[a.symbol] ?? 0) + 1;
    const formula = Object.keys(ELEMENTS)
      .filter(s => counts[s])
      .map(s => s + (counts[s] > 1 ? subscript(counts[s]) : ''))
      .join(' ');
    const valenceElectrons = atoms.reduce((n, a) => n + getElement(a.symbol).valenceElectrons, 0);
    summaryEl.innerHTML = `
      <dl class="kv">
        <dt>Atoms</dt><dd>${atoms.length} / ${model.maxAtoms}</dd>
        <dt>Composition</dt><dd>${formula}</dd>
        <dt>Valence electrons</dt><dd>${valenceElectrons}</dd>
      </dl>`;
  }

  function renderCard() {
    const atom = model.selected;
    if (!atom) {
      cardEl.hidden = true;
      return;
    }
    const el = getElement(atom.symbol);
    const note = el.valence === 0
      ? 'Noble gas: its outer shell is full, so it forms no covalent bonds.'
      : `Usually forms ${el.valence} covalent bond${el.valence > 1 ? 's' : ''}.`;
    cardEl.hidden = false;
    cardEl.style.setProperty('--el-color', el.color);
    cardEl.innerHTML = `
      <div class="card-head">
        <span class="card-symbol">${el.symbol}</span>
        <span><strong>${el.name}</strong><br><span class="muted">Z = ${el.Z}</span></span>
      </div>
      <dl class="kv">
        <dt>Configuration</dt><dd>${el.configuration}</dd>
        <dt>Valence electrons</dt><dd>${el.valenceElectrons}</dd>
        <dt>Electronegativity</dt><dd>${el.electronegativity ?? '—'}</dd>
        <dt>Covalent radius</dt><dd>${el.covalentRadius} pm</dd>
      </dl>
      <p class="card-note">${note}</p>
      <button type="button" class="btn btn-small" id="btn-delete">Remove atom</button>`;
    cardEl.querySelector('#btn-delete').addEventListener('click', () => model.removeAtom(atom.id));
  }

  model.on('changed', renderSummary);
  model.on('selection-changed', renderCard);
  model.on('atom-removed', renderCard);
  renderSummary();
  renderCard();
}

function subscript(n) {
  return String(n).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]);
}
