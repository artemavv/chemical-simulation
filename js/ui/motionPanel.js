import { hybridLabel } from '../chem/bonding.js';
import { twistEnergy } from '../sim/forcefield.js';
import { GAS_CONSTANT } from '../sim/simulation.js';
import { BOND_COLORS } from '../render/bondPreview.js';

const DEG = Math.PI / 180;
const BOND_SYMBOL = ['', '–', '=', '≡'];
const ENERGY_AXIS = 280;       // kJ/mol: one scale for all bonds, so single and double can be compared
const PLOT = { width: 250, height: 96, left: 30, right: 6, top: 8, bottom: 18 };
const ANGLE_SMOOTHING = 0.15;

/** "Motion" section of the panel: pause, temperature, speed, live angles and the twist test. */
export function setupMotionPanel({ root, motion, model, session, notify }) {
  const $ = sel => root.querySelector(sel);
  const section = $('#motion');
  const temperature = $('#temperature'), speed = $('#speed'), twist = $('#twist');
  const pauseBtn = $('#btn-pause'), releaseBtn = $('#btn-release'), bondSelect = $('#twist-bond');
  const symbol = id => model.getAtom(id)?.symbol ?? '?';
  const symbolAt = i => symbol(motion.sim.ids[i]);
  let angleMeans = new Map();
  let group = null; // twist group shown

  /* ---- temperature and speed (both sliders are non-linear) ---- */
  const showTemperature = () => {
    const T = motion.temperature;
    $('#temperature-value').textContent = `${T.toLocaleString('en-US')} K`;
    $('#temperature-note').textContent = describeTemperature(T);
    for (const b of root.querySelectorAll('[data-temperature]')) b.classList.toggle('active', Number(b.dataset.temperature) === T);
    showThermalEnergy();
  };
  const setTemperature = T => {
    motion.setTemperature(T);
    temperature.value = Math.sqrt(T);
    showTemperature();
  };
  temperature.addEventListener('input', () => {
    motion.setTemperature(Math.round(temperature.value ** 2 / 10) * 10);
    showTemperature();
  });
  for (const b of root.querySelectorAll('[data-temperature]')) b.addEventListener('click', () => setTemperature(Number(b.dataset.temperature)));

  function showThermalEnergy() {
    if (!motion.active) return;
    const weakest = motion.weakestBond();
    const thermal = GAS_CONSTANT * motion.temperature;
    $('#thermal').textContent = `Thermal energy RT = ${thermal < 10 ? thermal.toFixed(1) : Math.round(thermal)} kJ/mol` +
      (weakest ? `; weakest bond ${symbol(weakest.a)}${BOND_SYMBOL[weakest.order]}${symbol(weakest.b)}: ${weakest.energy} kJ/mol.` : '.');
  }

  const showSpeed = () => { $('#speed-value').textContent = `${motion.speed} fs per second`; };
  speed.addEventListener('input', () => {
    motion.speed = Number((10 ** Number(speed.value)).toPrecision(2));
    showSpeed();
  });
  $('#tumble').addEventListener('change', e => motion.setTumble(e.target.checked));
  pauseBtn.addEventListener('click', () => motion.setPaused(!motion.paused));
  $('#btn-restore').addEventListener('click', () => motion.restore());

  /* ---- angles ---- */
  function showAngles() {
    const now = new Map();
    for (const t of motion.sim.angles()) {
      const ends = [symbolAt(t.i), symbolAt(t.j)].sort();
      const label = `${ends[0]}–${symbolAt(t.c)}–${ends[1]}`;
      const info = session.analysis.atoms.get(motion.sim.ids[t.c]);
      const key = `${label}|${info.hybridization}|${info.lonePairs}`;
      const entry = now.get(key) ?? { label, info, sum: 0, n: 0 };
      entry.sum += t.value;
      entry.n++;
      now.set(key, entry);
    }
    const hot = motion.temperature > 0;
    $('#angles').innerHTML = [...now].map(([key, { label, info, sum, n }]) => {
      const mean = sum / n;
      const before = angleMeans.get(key);
      const smooth = hot && before !== undefined ? before + ANGLE_SMOOTHING * (mean - before) : mean;
      angleMeans.set(key, smooth);
      const squeezed = info.hybridization === 'sp3' && info.lonePairs > 0;
      const note = squeezed
        ? `squeezed by ${info.lonePairs} lone pair${info.lonePairs > 1 ? 's' : ''} (109.5° without)`
        : hybridLabel(info.hybridization);
      return `<div class="angle-row"><b>${label}</b><span class="num">${smooth.toFixed(1)}°</span><span class="muted">${note}</span></div>`;
    }).join('');
  }

  /* ---- twist test ---- */
  const groupLabel = g => g.path.map((p, k) => (k ? BOND_SYMBOL[motion.sim.field.bonds[g.pathBonds[k - 1]].order] : '') + symbolAt(p)).join('');
  function showTwistGroups() {
    const groups = motion.active ? motion.sim.twists : [];
    const previous = bondSelect.selectedIndex;
    bondSelect.innerHTML = '';
    groups.forEach((g, k) => bondSelect.add(new Option(`${groupLabel(g)}  (${g.pi ? 'σ + π' : g.pathBonds.length > 1 ? 'linear chain' : 'σ only'})`, k)));
    bondSelect.selectedIndex = previous >= 0 && previous < groups.length ? previous : 0;
    group = groups[bondSelect.selectedIndex] ?? null;
    $('#twist-controls').hidden = !group;
    $('#twist-none').hidden = !!group;
    if (!group) return;
    drawCurve();
    showTwist();
  }
  bondSelect.addEventListener('change', () => {
    motion.releaseTwist();
    group = motion.sim.twists[bondSelect.selectedIndex];
    drawCurve();
    showTwist();
  });
  twist.addEventListener('input', () => { if (group) motion.holdTwist(group, Number(twist.value) * DEG); });
  releaseBtn.addEventListener('click', () => motion.releaseTwist());

  const X = deg => PLOT.left + ((deg + 180) / 360) * (PLOT.width - PLOT.left - PLOT.right);
  const Y = e => PLOT.height - PLOT.bottom - (e / ENERGY_AXIS) * (PLOT.height - PLOT.top - PLOT.bottom);
  function drawCurve() {
    const points = [];
    for (let d = -180; d <= 180; d += 3) points.push(`${X(d).toFixed(1)},${Y(twistEnergy(group, d * DEG)).toFixed(1)}`);
    const color = group.pi ? BOND_COLORS.pi : BOND_COLORS.sigma;
    const base = Y(0);
    $('#twist-curve').innerHTML = `
      <svg viewBox="0 0 ${PLOT.width} ${PLOT.height}" role="img" aria-label="Energy needed to twist the ${groupLabel(group)} bond, up to ${Math.round(group.barrier)} kJ/mol">
        ${[100, 200].map(e => `<line class="grid" x1="${PLOT.left}" x2="${PLOT.width - PLOT.right}" y1="${Y(e)}" y2="${Y(e)}"/><text x="${PLOT.left - 4}" y="${Y(e) + 3}" text-anchor="end">${e}</text>`).join('')}
        <line class="axis" x1="${PLOT.left}" x2="${PLOT.width - PLOT.right}" y1="${base}" y2="${base}"/>
        <text x="${PLOT.left - 4}" y="${base + 3}" text-anchor="end">0</text>
        ${[-180, -90, 0, 90, 180].map(d => `<text x="${X(d)}" y="${PLOT.height - 4}" text-anchor="${d === -180 ? 'start' : d === 180 ? 'end' : 'middle'}">${d}°</text>`).join('')}
        <polyline points="${points.join(' ')}" stroke="${color}"/>
        <circle r="4.5" fill="${color}"/>
      </svg>`;
  }

  function showTwist() {
    if (!group) return;
    const possible = motion.sim.canTwist(group);
    twist.disabled = !possible;
    const held = motion.held === group;
    releaseBtn.disabled = !held;
    const angle = motion.sim.twistOf(group);
    const deg = Math.round(angle / DEG);
    if (!held) twist.value = deg;
    const energy = twistEnergy(group, angle);
    const dot = $('#twist-curve circle');
    dot?.setAttribute('cx', X(held ? Number(twist.value) : angle / DEG));
    dot?.setAttribute('cy', Y(energy));
    $('#twist-value').textContent = `${held ? twist.value : deg}°`;
    const cost = `Energy cost: ${energy < 10 ? energy.toFixed(1) : Math.round(energy)} of ${Math.round(group.barrier)} kJ/mol`;
    $('#twist-readout').innerHTML = !possible ? 'This bond is broken.'
      : group.pi ? `<b>π overlap: ${Math.round(Math.abs(Math.cos(angle)) * 100)} %</b> · σ overlap: 100 %<br>${cost}`
        : `<b>σ overlap: 100 %</b> at any angle<br>${group.barrier ? cost : 'Energy cost: almost none'}`;
    $('#twist-note').textContent = !held
      ? group.pi ? 'Drag the slider to twist one half of the molecule.' : 'Drag the slider: a σ bond looks the same from every side, so it turns almost freely.'
      : group.pi ? twistNote(Math.abs(angle / DEG)) : 'Head-on overlap does not change. Let go: the bond settles into the nearest comfortable position.';
  }

  /* ---- events ---- */
  motion.on('state', () => {
    section.hidden = !motion.active;
    if (!motion.active) { angleMeans = new Map(); return; }
    pauseBtn.textContent = motion.paused ? 'Resume' : 'Pause';
    pauseBtn.disabled = !!motion.held;
    if (!motion.held) showTwistGroups();
    markBroken();
    showTemperature();
  });
  motion.on('tick', () => {
    showAngles();
    showTwist();
  });
  motion.on('bonds', changes => {
    for (const { bond, broken } of changes) {
      const b = session.analysis.bonds[bond];
      const name = `${symbol(b.a)}${BOND_SYMBOL[b.order]}${symbol(b.b)}`;
      notify(broken ? `The ${name} bond broke: each atom keeps one electron of every shared pair.` : `The ${name} bond formed again.`);
    }
    markBroken();
    showThermalEnergy();
  });
  function markBroken() {
    for (const row of document.querySelectorAll('#analysis [data-bond]')) row.classList.toggle('broken', !!motion.sim.broken[row.dataset.bond]);
  }

  speed.value = Math.log10(motion.speed);
  showSpeed();
  setTemperature(motion.temperature);
}

function describeTemperature(T) {
  if (T === 0) return 'Absolute zero: the molecule rests in its best shape.';
  if (T < 250) return 'Colder than a freezer: small vibrations.';
  if (T <= 400) return 'About room temperature: covalent bonds hold easily.';
  if (T < 1500) return 'Oven to candle flame: stronger vibrations.';
  if (T < 4500) return 'Hot flame: in this short time only weak bonds may break.';
  if (T < 7000) return 'Like the surface of the Sun: most single bonds break sooner or later.';
  return 'Hotter than the surface of the Sun: only the strongest bonds last.';
}

function twistNote(deg) {
  if (deg < 20) return 'The p orbitals are nearly parallel: the π bond is intact.';
  if (deg < 75) return 'The p orbitals turn apart and the π bond weakens. Let go: it springs back.';
  if (deg <= 105) return 'The p orbitals are perpendicular: no π bond is left. The σ bond still holds the atoms.';
  return 'Past 90° the π bond forms again on the other side. Let go: the molecule settles turned by 180°.';
}
