import { getElement, ELEMENTS } from '../data/elements.js';
import { atomicOrbitals } from '../chem/orbitals.js';
import { ORBITAL_COLORS } from '../render/orbitalClouds.js';

/** Right-hand control panel: actions, display options, chamber summary, atom info card. */
export function setupPanel({ root, model, settings, sceneCtx, demo }) {
  const $ = sel => root.querySelector(sel);

  document.getElementById('demo-title').textContent = demo.title;
  $('#demo-description').textContent = demo.description;

  $('#btn-start').addEventListener('click', () => { /* bond formation: milestone M4 */ });
  $('#btn-reset').addEventListener('click', () => model.clear());
  $('#btn-view').addEventListener('click', () => sceneCtx.resetView());

  bindSettings(root, settings);
  renderLegend($('#orbital-legend'), settings);
  settings.on('changed', ({ key }) => key === 'colorMode' && renderLegend($('#orbital-legend'), settings));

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
      ${orbitalDiagram(atom.symbol)}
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

/**
 * Two-way binding between form controls and display settings.
 * Controls carry data-setting="key"; radios use their value, checkboxes their checked state,
 * ranges a number. Elements with data-requires="key" are disabled while that setting is false.
 */
function bindSettings(root, settings) {
  const controls = [...root.querySelectorAll('[data-setting]')];
  const sync = () => {
    for (const el of controls) {
      const value = settings.get(el.dataset.setting);
      if (el.type === 'checkbox') el.checked = value;
      else if (el.type === 'radio') el.checked = el.value === value;
      else el.value = value;
    }
    for (const el of root.querySelectorAll('[data-requires]')) {
      el.classList.toggle('disabled', !settings.get(el.dataset.requires));
      for (const input of el.querySelectorAll('input')) input.disabled = !settings.get(el.dataset.requires);
    }
  };
  for (const el of controls) {
    const key = el.dataset.setting;
    el.addEventListener(el.type === 'range' ? 'input' : 'change', () => {
      if (el.type === 'checkbox') settings.set(key, el.checked);
      else if (el.type === 'radio') { if (el.checked) settings.set(key, el.value); }
      else settings.set(key, Number(el.value));
    });
  }
  settings.on('changed', sync);
  sync();
}

function renderLegend(el, settings) {
  const items = settings.get('colorMode') === 'phase'
    ? [[ORBITAL_COLORS.phasePositive, 'ψ > 0'], [ORBITAL_COLORS.phaseNegative, 'ψ < 0']]
    : [[ORBITAL_COLORS.s, 's'], [ORBITAL_COLORS.px, 'pₓ'], [ORBITAL_COLORS.py, 'pᵧ'], [ORBITAL_COLORS.pz, 'p<sub>z</sub>'], [ORBITAL_COLORS.core, 'inner shell']];
  el.innerHTML = items.map(([c, label]) => `<span><i style="background:${c}"></i>${label}</span>`).join('');
}

/** Orbital box diagram of the valence shell: one box per orbital, arrows for electrons. */
function orbitalDiagram(symbol) {
  const valence = atomicOrbitals(symbol).filter(o => o.shell === 'valence');
  const groups = [];
  for (const o of valence) {
    const name = `${o.n}${o.kind}`;
    const g = groups.at(-1);
    if (g && g.name === name) g.orbitals.push(o); else groups.push({ name, orbitals: [o] });
  }
  const arrows = ['', '↑', '↑↓'];
  const html = groups.map(g => `
    <div class="orb-group">
      <div class="orb-boxes">${g.orbitals.map(o => `<span class="orb-box" title="${o.label}: ${o.electrons} e⁻">${arrows[o.electrons]}</span>`).join('')}</div>
      <div class="orb-name">${g.name}</div>
    </div>`).join('');
  return `<div class="orb-diagram" aria-label="Valence orbital diagram">${html}</div>`;
}

function subscript(n) {
  return String(n).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]);
}
