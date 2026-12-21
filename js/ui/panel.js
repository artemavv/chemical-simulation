import { getElement } from '../data/elements.js';
import { atomicOrbitals } from '../chem/orbitals.js';
import { ORBITAL_COLORS } from '../render/orbitalSurfaces.js';
import { BOND_COLORS } from '../render/bondPreview.js';
import { hybridLabel, describeFormula } from '../chem/bonding.js';

/** Right-hand control panel: actions, display options, chamber summary, atom info card. */
export function setupPanel({ root, model, settings, session, sceneCtx, demo }) {
  const $ = sel => root.querySelector(sel);
  // the Result and Atom cards sit in the left sidebar, outside root
  const $side = sel => document.querySelector(sel);

  $('#demo-description').textContent = demo.description;

  const startBtn = $('#btn-start');
  startBtn.addEventListener('click', () => session.run());
  $('#btn-reset').addEventListener('click', () => model.clear());

  const presetSelect = $('#preset-select');
  for (const p of demo.presets ?? []) presetSelect.add(new Option(`${p.name} · ${p.teaches}`, p.id));
  presetSelect.addEventListener('change', () => {
    const preset = demo.presets.find(p => p.id === presetSelect.value);
    presetSelect.value = '';
    if (!preset) return;
    model.clear();
    for (const a of preset.atoms) model.addAtom(a.symbol, a.position, { lockY: true });
  });

  const analysisEl = $side('#analysis');
  const updateStart = () => { startBtn.disabled = model.count === 0 || session.analysis != null; };
  session.on('analysis', analysis => {
    renderAnalysis(analysisEl, analysis, model);
    renderCard();
    updateStart();
    renderLegend($('#orbital-legend'), settings, !!analysis?.ok);
  });
  model.on('changed', updateStart);
  renderAnalysis(analysisEl, session.analysis, model);
  $('#btn-view').addEventListener('click', () => sceneCtx.resetView());

  bindSettings(root, settings);
  const enclosedOut = $('#enclosed-value');
  const showEnclosed = () => { enclosedOut.textContent = `${Math.round(settings.get('enclosed') * 100)} %`; };
  settings.on('changed', ({ key }) => key === 'enclosed' && showEnclosed());
  showEnclosed();
  renderLegend($('#orbital-legend'), settings);
  settings.on('changed', ({ key }) => (key === 'colorMode' || key === 'bondsOnly') && renderLegend($('#orbital-legend'), settings, !!session.analysis?.ok));

  const summaryEl = $('#chamber-summary');
  const cardEl = $side('#atom-card');

  function renderSummary() {
    const atoms = model.atoms;
    if (atoms.length === 0) {
      summaryEl.innerHTML = '<p class="muted">The chamber is empty. Drag atoms from the palette on the left.</p>';
      return;
    }
    const { formula } = describeFormula(atoms.map(a => a.symbol));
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
      cardEl.style.removeProperty('--el-color');
      cardEl.innerHTML = '<p class="muted small">No atom selected</p>';
      return;
    }
    const el = getElement(atom.symbol);
    const note = el.valence === 0
      ? 'Noble gas: its outer shell is full, so it forms no covalent bonds.'
      : `Usually forms ${el.valence} covalent bond${el.valence > 1 ? 's' : ''}.`;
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
      ${roleInMolecule(session.analysis?.atoms.get(atom.id))}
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

const BOND_SYMBOL = ['', '–', '=', '≡'];
const SEVERITY_ICON = { info: 'ℹ', warning: '⚠', error: '✖' };
const escapeHtml = s => s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

/** Results of Start: molecules with bonds and hybridization, then explanations of problems. */
function renderAnalysis(el, analysis, model) {
  if (!analysis) {
    el.innerHTML = '<h2>Result</h2><p class="muted small">Press Start to see the result</p>';
    return;
  }
  const sym = id => model.getAtom(id).symbol;
  const sigmaPi = b => b.pi === 0 ? 'σ' : `σ + ${b.pi > 1 ? b.pi : ''}π`;
  const molecules = analysis.molecules.filter(m => !m.isolated);

  const moleculeHtml = molecules.map(m => {
    // Group atoms by element + role, e.g. "C ×2 · sp² · 0 lone pairs".
    const roles = new Map();
    for (const id of m.atomIds) {
      const a = analysis.atoms.get(id);
      const key = `${a.symbol}|${a.hybridization}|${a.lonePairs}`;
      roles.set(key, { a, count: (roles.get(key)?.count ?? 0) + 1 });
    }
    const roleRows = [...roles.values()].map(({ a, count }) =>
      `<li><b>${a.symbol}</b>${count > 1 ? ` ×${count}` : ''} · ${a.hybridization === 'p' ? 'unhybridized (p)' : hybridLabel(a.hybridization)}` +
      ` · ${a.lonePairs} lone pair${a.lonePairs === 1 ? '' : 's'}</li>`).join('');
    const bondRows = m.bonds.map(b => `
      <tr data-bond="${analysis.bonds.indexOf(b)}">
        <td><b>${sym(b.a)}${BOND_SYMBOL[b.order]}${sym(b.b)}</b></td>
        <td style="color:${b.pi ? BOND_COLORS.pi : BOND_COLORS.sigma}">${sigmaPi(b)}</td>
        <td>${Math.round(b.length * 100)} pm</td>
        <td>${b.energy ?? '—'}${b.energy ? ' kJ/mol' : ''}</td>
      </tr>`).join('');
    return `
      <div class="molecule">
        <div class="molecule-head"><span class="molecule-formula">${m.formula}</span>${m.name ? `<span class="muted">${m.name}</span>` : ''}</div>
        <div class="small">${m.sigma} σ bond${m.sigma === 1 ? '' : 's'}, ${m.pi} π bond${m.pi === 1 ? '' : 's'}</div>
        <table class="bond-table">${bondRows}</table>
        <ul class="roles small">${roleRows}</ul>
      </div>`;
  }).join('');

  const issuesHtml = analysis.issues.map(i =>
    `<li class="issue ${i.severity}"><span>${SEVERITY_ICON[i.severity]}</span>${escapeHtml(i.message)}</li>`).join('');

  el.innerHTML = `
    <h2>Result</h2>
    ${molecules.length ? moleculeHtml : '<p class="small">No bonds can form with these atoms.</p>'}
    ${issuesHtml ? `<ul class="issues">${issuesHtml}</ul>` : ''}`;
}

/** Atom card section describing the atom's role after Start. */
function roleInMolecule(info) {
  if (!info || info.sigma === 0) return '';
  return `
    <dl class="kv role">
      <dt>Hybridization</dt><dd>${info.hybridization === 'p' ? 'none (p)' : hybridLabel(info.hybridization)}</dd>
      <dt>σ / π bonds</dt><dd>${info.sigma} / ${info.pi}</dd>
      <dt>Lone pairs</dt><dd>${info.lonePairs}</dd>
      ${info.unpaired ? `<dt>Unpaired e⁻</dt><dd>${info.unpaired}</dd>` : ''}
    </dl>`;
}

/**
 * Two-way binding between form controls and display settings.
 * Controls carry data-setting="key"; radios use their value, checkboxes their checked state,
 * ranges a number. Elements with data-requires="key" are disabled while that setting is false.
 */
export function bindSettings(root, settings) {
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

function renderLegend(el, settings, bonded = false) {
  const overlap = [[ORBITAL_COLORS.sigmaOverlap, 'σ overlap'], [ORBITAL_COLORS.piOverlap, 'π overlap']];
  const items = bonded && settings.get('bondsOnly')
    ? overlap
    : settings.get('colorMode') === 'phase'
    ? [[ORBITAL_COLORS.phasePositive, 'ψ > 0'], [ORBITAL_COLORS.phaseNegative, 'ψ < 0'], ...(bonded ? overlap : [])]
    : bonded
      ? [[ORBITAL_COLORS.sigma, 'σ-bond orbital'], [ORBITAL_COLORS.pi, 'π orbital'], [ORBITAL_COLORS.lone, 'lone pair'],
         [ORBITAL_COLORS.radical, 'unpaired e⁻'], ...overlap]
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

