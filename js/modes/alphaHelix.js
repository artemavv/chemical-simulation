import { PeptideSimulation, HydrogenBondTracker } from '../sim/peptideSim.js';
import { HelixViews } from '../render/helixViews.js';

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
 * α-helix mode: a poly-alanine chain folded into an α-helix (secondary structure only) moving at
 * a chosen temperature. Its hydrogen bonds break and form; when hot enough, the helix unfolds.
 * Nothing is added to the chamber; the view can be turned.
 */
export function setupAlphaHelix({ demo, sceneCtx }) {
  const sim = new PeptideSimulation(demo.residues, demo.halfExtents);
  sim.temperature = demo.startTemperature;
  const tracker = new HydrogenBondTracker();
  const views = new HelixViews({ sceneCtx, topology: sim.topology });
  let from = sim.positions, to = from; // the two keyframes the drawn atoms move between
  let phase = 0;                 // 0 … 1 from `from` to `to`
  let shown = from;              // what is drawn
  let bonds = tracker.update(sim.contacts(shown)); // found in the drawn positions, so they match the picture
  let paused = true;             // starts still: the student presses Start
  let speed = demo.startSpeed;   // × MOVES_PER_SECOND
  let sinceTable = Infinity;

  const $ = id => document.getElementById(id);
  $('a-description').textContent = demo.description;
  $('a-view').addEventListener('click', () => sceneCtx.resetView());

  /* ---- temperature ---- */
  const slider = $('a-temperature');
  const setTemperature = T => {
    sim.temperature = T;
    slider.value = T;
    $('a-temperature-value').textContent = `${T} K (${T - 273} °C)`;
    $('a-temperature-note').textContent = describeTemperature(T);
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
    sim.reset();
    tracker.clear();
    from = to = shown = sim.positions;
    phase = 0;
    bonds = tracker.update(sim.contacts(shown));
    sinceTable = Infinity;
  });

  /* ---- bond table: the seven bonds of the ideal helix, C=O(i) ··· H–N(i + 4) ---- */
  const pairs = Array.from({ length: demo.residues - 4 }, (_, k) => ({ acceptorResidue: k + 1, donorResidue: k + 5 }));
  const table = $('a-table');
  table.innerHTML = `
    <tr><th>C=O</th><th></th><th>N–H</th><th>H···O</th><th></th></tr>
    ${pairs.map((p, k) => `<tr data-index="${k}">
      <td>${p.acceptorResidue}</td><td class="muted">→</td><td>${p.donorResidue}</td><td class="length"></td><td class="state"></td></tr>`).join('')}`;
  const rows = [...table.querySelectorAll('tr[data-index]')];
  rows.forEach((row, k) => {
    row.addEventListener('mouseenter', () => views.highlight(pairs[k]));
    row.addEventListener('mouseleave', () => views.highlight(null));
  });
  const hydrogenOf = residue => sim.topology.atoms.findIndex(a => a.name === 'H' && a.residue === residue);
  const oxygenOf = residue => sim.topology.atoms.findIndex(a => a.name === 'O' && a.residue === residue);
  const pairAtoms = pairs.map(p => [hydrogenOf(p.donorResidue), oxygenOf(p.acceptorResidue)]);

  function showTable() {
    const positions = shown;
    const formed = new Set(bonds.map(b => `${b.acceptorResidue}-${b.donorResidue}`));
    let native = 0;
    pairs.forEach((p, k) => {
      const [h, o] = pairAtoms[k];
      const on = formed.has(`${p.acceptorResidue}-${p.donorResidue}`);
      native += on;
      const d = Math.hypot(...positions[h].map((v, j) => v - positions[o][j]));
      rows[k].classList.toggle('broken', !on);
      rows[k].querySelector('.length').textContent = `${d.toFixed(1)} Å`;
      rows[k].querySelector('.state').textContent = on ? '✓' : '—';
    });
    const other = bonds.length - native;
    $('a-count').textContent = bonds.length;
    $('a-summary').textContent = `${native} of ${pairs.length} helix bonds · ${Math.round(sim.helicity * 100)} % helical`;
    $('a-other').textContent = other === 0 ? '' : `${other} other hydrogen bond${other > 1 ? 's' : ''} between amino acids that are not 4 apart.`;
  }

  /* ---- animation ---- */
  sceneCtx.onFrame(dt => {
    if (!paused) {
      phase += (dt * speed * MOVES_PER_SECOND) / MOVES_PER_KEYFRAME;
      for (let k = 0; phase >= 1 && k < MAX_KEYFRAMES_PER_FRAME; k++) {
        sim.run(MOVES_PER_KEYFRAME);
        from = to;
        to = sim.positions;
        phase -= 1;
      }
      phase = Math.min(phase, 1); // behind after a stall: drop the rest rather than catch up
      const u = phase * phase * (3 - 2 * phase); // ease in and out: no sudden turn at each keyframe
      const f = 1 - Math.exp((-dt * speed) / SMOOTHING); // in simulation time: slow motion replays the ×1 picture
      shown = shown.map((p, k) => p.map((v, j) => v + (from[k][j] + (to[k][j] - from[k][j]) * u - v) * f));
      bonds = tracker.update(sim.contacts(shown));
    }
    views.update(shown, bonds);
    sinceTable += dt;
    if (sinceTable >= TABLE_INTERVAL) { showTable(); sinceTable = 0; }
  });

  views.update(shown, bonds);
  setTemperature(demo.startTemperature);
  speedSlider.value = Math.log10(speed);
  showSpeed();
  showTable();
  return { sim, views, sceneCtx, get shown() { return shown; } };
}

function describeTemperature(T) {
  if (T === 0) return 'Absolute zero: nothing moves, the helix is perfect.';
  if (T < 200) return 'Cold: the chain only trembles; all hydrogen bonds hold.';
  if (T < 330) return 'Around room temperature: the helix holds, but the bonds at its ends keep breaking and forming again (the ends "fray").';
  if (T < 400) return 'Hot: hydrogen bonds break more and more often and parts of the chain unwind. Heat destroys the shape of proteins like this: they denature, as when an egg is cooked.';
  return 'Very hot: hardly any hydrogen bond lasts; the chain is a random coil.';
}
