import { getMolecule } from '../data/molecules.js';
import { GAS_CONSTANT } from '../sim/simulation.js';
import { ionShell } from '../chem/hydrogenBonds.js';
import { bindSettings } from './panel.js';

/** Covalent bond energies for comparison, kJ/mol. */
const COVALENT = { 'O–H': 463, 'N–H': 391 };
const plural = (n, word) => `${n} ${word}${n === 1 ? '' : 's'}`;

/** Right-hand panel of the hydrogen-bond mode, and the hint shown over the chamber. */
export function setupHydrogenPanel({ root, captionEl, model, settings, motion, sceneCtx, demo, notify }) {
  const $ = sel => root.querySelector(sel);
  // the bonds and molecule cards sit in the left sidebar, outside root
  const $side = sel => document.querySelector(sel);
  $('#h-description').textContent = demo.description;
  bindSettings(root, settings);
  $('#h-view').addEventListener('click', () => sceneCtx.resetView());

  /* ---- start, reset, examples ---- */
  const startBtn = $('#h-start');
  startBtn.addEventListener('click', () => motion.toggle());
  $('#h-reset').addEventListener('click', () => model.clear());
  const presetSelect = $('#h-preset');
  for (const p of demo.presets) presetSelect.add(new Option(`${p.name} · ${p.teaches}`, p.id));
  presetSelect.addEventListener('change', () => {
    const preset = demo.presets.find(p => p.id === presetSelect.value);
    presetSelect.value = '';
    if (!preset) return;
    model.clear();
    for (const { species, position } of preset.molecules) model.add(species, position ?? model.findFreeSpot());
    setTemperature(preset.temperature);
  });

  /* ---- temperature and speed ---- */
  const temperature = $('#h-temperature'), speed = $('#h-speed');
  const chips = [...root.querySelectorAll('[data-temperature]')];
  function setTemperature(kelvin) {
    temperature.value = kelvin;
    motion.setTemperature(kelvin);
  }
  temperature.addEventListener('input', () => motion.setTemperature(Number(temperature.value)));
  for (const chip of chips) chip.addEventListener('click', () => setTemperature(Number(chip.dataset.temperature)));
  function showTemperature() {
    const T = motion.temperature;
    $('#h-temperature-value').textContent = `${T} K (${Math.round(T - 273.15)} °C)`.replace('-', '−');
    $('#h-temperature-note').textContent = `${describeTemperature(T)} Thermal energy RT = ${(GAS_CONSTANT * T).toFixed(1)} kJ/mol.`;
    for (const chip of chips) chip.classList.toggle('active', Number(chip.dataset.temperature) === T);
  }
  const showSpeed = () => { $('#h-speed-value').textContent = `${(motion.speed / 1000).toLocaleString('en-US')} ps per second`; };
  speed.addEventListener('input', () => {
    motion.speed = Number((10 ** Number(speed.value)).toPrecision(2));
    showSpeed();
  });

  /* ---- readings ---- */
  function showBonds() {
    const n = motion.started ? motion.bonds.length : 0;
    $side('#h-bonds .bond-count').hidden = !motion.started;
    if (!motion.started) {
      $side('#h-table').innerHTML = '';
      $side('#h-note').textContent = 'No bonds';
      return;
    }
    const average = motion.averageBonds();
    $side('#h-count').textContent = n;
    $side('#h-average').textContent = average === null ? '' : `average ${average.toFixed(1)} over the last 5 ps`;
    $side('#h-table').innerHTML = n === 0 ? '' : `
      <tr><th>Type</th><th>Number</th><th>H···Y</th><th>Angle</th><th>Energy</th></tr>
      ${motion.hydrogenBonds.summary().map(t => `<tr>
        <td><b>${t.type}</b></td><td>${t.count}</td><td>${t.length.toFixed(2)} Å</td><td>${Math.round(t.angle)}°</td>
        <td>${Math.round(t.energy)}</td></tr>`.replace('>-', '>−')).join('')}`;
    const donors = new Set(motion.bonds.map(b => b.type.slice(0, 3)));
    $side('#h-note').textContent = n === 0
      ? 'No bonds'
      : `Energy of the two molecules together, in kJ/mol. For comparison, breaking a covalent bond costs ${[...donors].map(d => `${COVALENT[d]} (${d})`).join(' or ')} kJ/mol.`;
  }

  function showSummary() {
    const counts = demo.molecules.map(id => [getMolecule(id), model.molecules.filter(m => m.species === id).length]).filter(([, n]) => n);
    $('#h-summary').innerHTML = counts.length === 0
      ? '<p class="muted">The chamber is empty. Drag molecules from the palette on the left.</p>'
      : `<dl class="kv"><dt>Particles</dt><dd>${model.count} / ${model.maxMolecules}</dd>
          <dt>Composition</dt><dd>${counts.map(([m, n]) => `${n} ${m.formula}`).join(' + ')}</dd></dl>`;
    startBtn.disabled = model.count === 0;
  }

  const card = $side('#h-card');
  function showCard() {
    const m = model.selected;
    if (!m) {
      card.style.removeProperty('--el-color');
      card.innerHTML = '<p class="muted small">No molecule selected</p>';
      return;
    }
    const species = getMolecule(m.species);
    card.style.setProperty('--el-color', species.color);
    card.innerHTML = `
      <div class="card-head"><span class="card-symbol">${species.formula}</span>
        <span><strong>${species.name}</strong><br><span class="muted">${species.isIon ? `charge +${species.charge}` : `${species.heavy}–H bonds, ${species.angle.toFixed(1)}°`}</span></span></div>
      <dl class="kv">
        ${species.isIon
          ? '<dt>Molecules around it</dt><dd id="h-shell"></dd><dt>Mean distance to O / N</dt><dd id="h-shell-length"></dd>'
          : '<dt>H atoms donated</dt><dd id="h-donated"></dd><dt>Lone pairs accepting</dt><dd id="h-accepted"></dd>'}
      </dl>
      <p class="card-note">${species.facts}</p>
      <button type="button" class="btn btn-small">Remove ${species.isIon ? 'ion' : 'molecule'}</button>`;
    card.querySelector('button').addEventListener('click', () => model.remove(m.id));
    showCardCounts();
  }
  function showCardCounts() {
    const m = model.selected;
    if (!m) return;
    const species = getMolecule(m.species);
    if (species.isIon) {
      const { count, length } = ionShell(m, model.molecules);
      $side('#h-shell').textContent = count;
      $side('#h-shell-length').textContent = length === null ? '–' : `${length.toFixed(2)} Å`;
      return;
    }
    const { donated, accepted } = motion.hydrogenBonds.countOf(m.id);
    $side('#h-donated').textContent = `${donated} of ${species.atoms.length - 1}`;
    $side('#h-accepted').textContent = `${accepted} of ${species.lonePairs.length}`;
  }

  function showCaption() {
    const n = motion.bonds.length;
    const ions = model.molecules.filter(m => getMolecule(m.species).isIon).length;
    const [title, text] = model.count === 0
      ? ['Add molecules', 'Drag water, ammonia or an ion from the left into the chamber, or load an example.']
      : !motion.started
        ? ['Ready', `Drag a molecule to move it, Shift + drag to turn it. Then press Start${model.count === 1 ? ' — but a single particle has no partner to attract' : ''}.`]
        : n === 0
          ? ['No hydrogen bonds yet', model.count - ions < 2 ? 'A hydrogen bond needs two molecules. An ion only attracts lone pairs, by its charge. Add another molecule.'
            : 'The molecules turn so that a δ+ hydrogen atom of one faces a lone pair of another. Hot molecules may fly past each other.']
          : [plural(n, 'hydrogen bond'), 'Each dashed line joins a δ+ hydrogen atom to a lone pair of another molecule. Pull a molecule away quickly to break its bonds, or slowly to take its partners along.' +
            (ions ? ' The positive ion is not hydrogen-bonded: it pulls the δ− sides of the molecules towards itself. Select it to count its neighbours.' : '')];
    captionEl.hidden = false;
    captionEl.querySelector('.caption-title').textContent = title;
    captionEl.querySelector('.caption-text').textContent = text;
  }

  let announced = false;
  motion.on('bonds', ({ formed }) => {
    if (formed.length && !announced) notify(`A hydrogen bond formed: ${formed[0].type}`);
    if (formed.length) announced = true;
    showCardCounts();
    showCaption();
  });
  motion.on('tick', () => { showBonds(); showCardCounts(); });
  motion.on('state', () => {
    if (!motion.started) announced = false;
    startBtn.textContent = !motion.started ? 'Start' : motion.paused ? 'Resume' : 'Pause';
    showTemperature();
    showBonds();
    showCaption();
  });
  model.on('changed', () => { showSummary(); showCaption(); });
  model.on('selection-changed', showCard);

  // the colour key lists lone pairs only while they are drawn
  const showLoneKey = () => { $side('#h-key-lone').hidden = !settings.get('showLonePairs'); };
  settings.on('changed', ({ key }) => key === 'showLonePairs' && showLoneKey());
  showLoneKey();

  speed.value = Math.log10(motion.speed);
  showSpeed();
  showSummary();
  showBonds();
  showCard();
  setTemperature(motion.temperature);
}

function describeTemperature(T) {
  if (T === 0) return 'Absolute zero: the molecules settle into the nearest comfortable arrangement.';
  if (T < 130) return 'Very cold: hydrogen bonds hold.';
  if (T < 240) return 'Cold: bonds between water molecules hold, those between ammonia molecules come and go.';
  if (T < 330) return 'Around room temperature: bonds keep breaking and forming, within picoseconds.';
  if (T < 420) return 'Hot: molecules often escape from each other.';
  return 'Very hot: mostly a gas, with only brief hydrogen bonds. The covalent bonds still hold.';
}
