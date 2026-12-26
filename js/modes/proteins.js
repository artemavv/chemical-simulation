import { PeptideSimulation, HydrogenBondTracker } from '../sim/peptideSim.js';
import { SheetSimulation } from '../sim/sheetSim.js';
import { PeptideViews } from '../render/peptideViews.js';

const MOVES_PER_SECOND = 15000; // Monte Carlo trial moves per second at speed ×1 (≈ 8 ms of work per frame at 60 fps)
/**
 * The simulation runs in small batches ("keyframes"); the atoms are drawn moving in a straight line
 * from one keyframe to the next. At low speed a keyframe lasts several frames, so the atoms glide
 * slowly instead of trembling at full frame rate: real slow motion.
 */
const MOVES_PER_KEYFRAME = 250;  // one frame at 60 fps and ×1; at ×0.14 a keyframe lasts 7 frames, so the motion is 7× slower
const MAX_KEYFRAMES_PER_FRAME = 2; // ≤ 500 moves: keeps a frame within ≈ 16 ms of work, even at ×2 or after a stall
const SMOOTHING = 0.05;          // s at ×1: softens the jumps; stretched with the speed like everything else
const TABLE_INTERVAL = 0.2;    // s between updates of the bond table

/**
 * Protein structures mode: one secondary structure at a time (α-helix, parallel or antiparallel
 * β-sheet), moving at a chosen temperature. Its hydrogen bonds break and form; when hot enough, the
 * structure falls apart. Nothing is added to the chamber; the view can be turned. Each structure
 * keeps its own state, so switching back finds it as it was left.
 */
export function setupProteins({ demo, sceneCtx }) {
  const $ = id => document.getElementById(id);
  let paused = true;             // starts still: the student presses Start
  let speed = demo.startSpeed;   // × MOVES_PER_SECOND
  let temperature = demo.startTemperature;
  let sinceTable = Infinity;
  const built = new Map();       // structure id → its simulation, views and drawn state
  let current = null;

  $('a-view').addEventListener('click', () => sceneCtx.resetView());

  /* ---- structure choice ---- */
  const chooser = $('a-structure');
  for (const structure of demo.structures) {
    const label = document.createElement('label');
    label.innerHTML = `<input type="radio" name="a-structure" value="${structure.id}"> ${structure.title}`;
    label.firstChild.addEventListener('change', () => show(structure.id));
    chooser.append(label);
  }

  function build(structure) {
    const sim = structure.kind === 'sheet'
      ? new SheetSimulation(structure)
      : new PeptideSimulation(structure.residues, structure.halfExtents);
    const views = new PeptideViews({ sceneCtx, topology: sim.topology, arrows: structure.kind === 'sheet', links: sim.links ?? [] });
    const tracker = new HydrogenBondTracker();
    const { atoms } = sim.topology;
    // the bonds of the ideal structure, as found from its positions
    const native = sim.contacts().filter(c => c.strength > 0.5)
      .map(c => ({ acceptorResidue: c.acceptorResidue, donorResidue: c.donorResidue, hydrogen: c.hydrogen, acceptor: c.acceptor }));
    const chainOf = r => atoms.find(a => a.residue === r).chain ?? 0;
    native.sort((p, q) => Math.min(chainOf(p.acceptorResidue), chainOf(p.donorResidue)) - Math.min(chainOf(q.acceptorResidue), chainOf(q.donorResidue)) ||
      Math.min(p.acceptorResidue, p.donorResidue) - Math.min(q.acceptorResidue, q.donorResidue) || p.acceptorResidue - q.acceptorResidue);
    const labelOf = r => atoms.find(a => a.residue === r).label ?? r;
    const state = { structure, sim, views, tracker, native, labelOf, from: sim.positions, phase: 0 };
    state.to = state.shown = state.from;
    state.bonds = tracker.update(sim.contacts(state.shown));
    views.update(state.shown, state.bonds);
    return state;
  }

  function show(id) {
    const structure = demo.structures.find(s => s.id === id);
    if (!built.has(id)) built.set(id, build(structure));
    for (const [key, state] of built) state.views.visible = key === id;
    current = built.get(id);
    current.sim.temperature = temperature;
    for (const input of chooser.querySelectorAll('input')) input.checked = input.value === id;
    sceneCtx.setChamber(structure.halfExtents);
    sceneCtx.resetView();

    $('a-description').textContent = structure.description;
    $('a-note').textContent = structure.note;
    $('a-restore').textContent = structure.restoreLabel;
    $('a-trace-label').textContent = structure.traceLabel;
    $('a-loop-key').hidden = structure.kind !== 'sheet';
    $('a-table-note').textContent = structure.tableNote;
    $('a-temperature-note').textContent = describeTemperature(temperature, structure);
    buildTable();
  }

  /* ---- temperature ---- */
  const slider = $('a-temperature');
  const setTemperature = T => {
    temperature = T;
    if (current) current.sim.temperature = T;
    slider.value = T;
    $('a-temperature-value').textContent = `${T} K (${T - 273} °C)`;
    $('a-temperature-note').textContent = current ? describeTemperature(T, current.structure) : '';
  };
  slider.addEventListener('input', () => setTemperature(Number(slider.value)));
  for (const chip of document.querySelectorAll('#alpha-panel [data-temperature]'))
    chip.addEventListener('click', () => setTemperature(Number(chip.dataset.temperature)));

  /* ---- speed: trial moves per second; Monte Carlo steps have no real duration ---- */
  const speedSlider = $('a-speed');
  const showSpeed = () => {
    $('a-speed-value').textContent = `×${speed < 1 ? speed.toFixed(2).replace(/0$/, '') : speed.toFixed(1).replace(/\.0$/, '')}` +
      (speed < 0.6 ? ' (slow motion)' : speed > 1.4 ? ' (fast)' : '');
  };
  speedSlider.addEventListener('input', () => {
    speed = Number((10 ** Number(speedSlider.value)).toPrecision(2));
    showSpeed();
  });

  /* ---- pause, restore ---- */
  const startBtn = $('a-start');
  startBtn.addEventListener('click', () => {
    paused = !paused;
    startBtn.textContent = paused ? 'Start' : 'Pause';
  });
  $('a-restore').addEventListener('click', () => {
    const s = current;
    s.sim.reset();
    s.tracker.clear();
    s.from = s.to = s.shown = s.sim.positions;
    s.phase = 0;
    s.bonds = s.tracker.update(s.sim.contacts(s.shown));
    sinceTable = Infinity;
  });

  /* ---- bond table: the bonds of the ideal structure, C=O ··· H–N ---- */
  const table = $('a-table');
  let rows = [];
  function buildTable() {
    const { native, labelOf, views } = current;
    table.innerHTML = `
      <tr><th>C=O</th><th></th><th>N–H</th><th>H···O</th><th></th></tr>
      ${native.map((p, k) => `<tr data-index="${k}">
        <td>${labelOf(p.acceptorResidue)}</td><td class="muted">→</td><td>${labelOf(p.donorResidue)}</td><td class="length"></td><td class="state"></td></tr>`).join('')}`;
    rows = [...table.querySelectorAll('tr[data-index]')];
    rows.forEach((row, k) => {
      row.addEventListener('mouseenter', () => views.highlight(native[k]));
      row.addEventListener('mouseleave', () => views.highlight(null));
    });
    sinceTable = Infinity;
  }

  function showTable() {
    const { native, shown: positions, bonds, sim, structure } = current;
    const formed = new Set(bonds.map(b => `${b.hydrogen}-${b.acceptor}`));
    let count = 0;
    native.forEach((p, k) => {
      const on = formed.has(`${p.hydrogen}-${p.acceptor}`);
      count += on;
      const d = Math.hypot(...positions[p.hydrogen].map((v, j) => v - positions[p.acceptor][j]));
      rows[k].classList.toggle('broken', !on);
      rows[k].querySelector('.length').textContent = `${d.toFixed(1)} Å`;
      rows[k].querySelector('.state').textContent = on ? '✓' : '—';
    });
    const other = bonds.length - count;
    const helix = structure.kind === 'helix';
    $('a-count').textContent = bonds.length;
    $('a-summary').textContent = helix
      ? `${count} of ${native.length} helix bonds · ${Math.round(sim.helicity * 100)} % helical`
      : `${count} of ${native.length} sheet bonds · ${Math.round(sim.extended * 100)} % stretched (β)`;
    $('a-other').textContent = other === 0 ? '' : `${other} other hydrogen bond${other > 1 ? 's' : ''}` +
      (helix ? ' between amino acids that are not 4 apart.' : ' that the ideal sheet does not have.');
  }

  /* ---- animation ---- */
  sceneCtx.onFrame(dt => {
    const s = current;
    if (!paused) {
      s.phase += (dt * speed * MOVES_PER_SECOND) / MOVES_PER_KEYFRAME;
      for (let k = 0; s.phase >= 1 && k < MAX_KEYFRAMES_PER_FRAME; k++) {
        s.sim.run(MOVES_PER_KEYFRAME);
        s.from = s.to;
        s.to = s.sim.positions;
        s.phase -= 1;
      }
      s.phase = Math.min(s.phase, 1); // behind after a stall: drop the rest rather than catch up
      const u = s.phase * s.phase * (3 - 2 * s.phase); // ease in and out: no sudden turn at each keyframe
      const f = 1 - Math.exp((-dt * speed) / SMOOTHING); // in simulation time: slow motion replays the ×1 picture
      const { from, to } = s;
      s.shown = s.shown.map((p, k) => p.map((v, j) => v + (from[k][j] + (to[k][j] - from[k][j]) * u - v) * f));
      s.bonds = s.tracker.update(s.sim.contacts(s.shown));
    }
    s.views.update(s.shown, s.bonds);
    sinceTable += dt;
    if (sinceTable >= TABLE_INTERVAL) { showTable(); sinceTable = 0; }
  });

  setTemperature(demo.startTemperature);
  speedSlider.value = Math.log10(speed);
  showSpeed();
  show(demo.structures[0].id);
  showTable();
  return { sceneCtx, get current() { return current; }, structures: built, show };
}

function describeTemperature(T, { kind }) {
  if (kind === 'sheet') {
    if (T === 0) return 'Absolute zero: nothing moves, the sheet is perfect.';
    if (T < 200) return 'Cold: the strands only tremble; all hydrogen bonds hold.';
    if (T < 330) return 'Around room temperature: the sheet holds, but the bonds at the ends of the strands keep breaking and forming again.';
    if (T < 420) return 'Hot: hydrogen bonds break more and more often and the strands peel apart, the parallel sheet sooner than the antiparallel one. Heat destroys the shape of proteins like this: they denature, as when an egg is cooked.';
    return 'Very hot: hardly any hydrogen bond lasts; the strands flop about as random coils.';
  }
  if (T === 0) return 'Absolute zero: nothing moves, the helix is perfect.';
  if (T < 200) return 'Cold: the chain only trembles; all hydrogen bonds hold.';
  if (T < 330) return 'Around room temperature: the helix holds, but the bonds at its ends keep breaking and forming again (the ends "fray").';
  if (T < 400) return 'Hot: hydrogen bonds break more and more often and parts of the chain unwind. Heat destroys the shape of proteins like this: they denature, as when an egg is cooked.';
  return 'Very hot: hardly any hydrogen bond lasts; the chain is a random coil.';
}
