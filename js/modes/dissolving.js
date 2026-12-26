import { DisplaySettings } from '../core/display.js';
import { IONS, getSalt } from '../data/salts.js';
import { analyseSolution, shellOf } from '../chem/hydration.js';
import { SaltWaterViews } from '../render/saltWaterViews.js';
import { bindSettings } from '../ui/panel.js';

const KEYFRAME = 20;           // fs of simulated time between the positions sent by the worker
const AHEAD = 8;               // keyframes computed in advance
const READOUT_INTERVAL = 0.25; // s between updates of the readings
const AVERAGE_OVER = 8;        // readings averaged for the water shells, which fluctuate
const STATES = { free: 'free, surrounded by water', pair: 'paired with one opposite ion', crystal: 'in a larger piece' };

/**
 * Dissolving mode: a small crystal in water. The simulation runs in a worker, which sends keyframes;
 * the atoms are drawn moving in a straight line from one to the next.
 */
export function setupDissolving({ demo, sceneCtx }) {
  const $ = id => document.getElementById(id);
  const root = $('dissolving-panel'), caption = $('dissolving-caption'), card = $('d-card');
  const settings = new DisplaySettings({ water: 'shell', showLabels: true, realSizes: false });
  const views = new SaltWaterViews({ sceneCtx, settings });
  bindSettings(root, settings);
  $('d-view').addEventListener('click', () => sceneCtx.resetView());
  $('d-note').textContent = demo.note;

  let compound = null, salt = null;
  let temperature = demo.startTemperature, speed = demo.startSpeed;
  let started = false, paused = false, ready = false;
  let waterCount = 0;
  let queue = [], asked = 0, from = null, to = null, shown = null, phase = 0;
  let selected = null, sinceReadout = 0, history = [];
  let run = 0;

  /* ---- worker ---- */
  const worker = new Worker(new URL('../workers/saltWorker.js', import.meta.url), { type: 'module' });
  worker.onerror = event => {
    console.error('salt worker error', event.message);
    setCaption('The simulation failed', 'Please reload the page.');
  };
  worker.onmessage = ({ data }) => {
    if (data.run !== run) return; // from a crystal that was replaced meanwhile
    if (ready) {
      asked--;
      queue.push(data);
      return;
    }
    ready = true;
    waterCount = data.waterCount;
    from = to = data;
    shown = Float32Array.from(data.sites);
    views.build(salt, waterCount);
    $('d-start').disabled = false;
    draw(Infinity);
    showReadings();
  };
  const ask = () => {
    while (asked + queue.length < AHEAD) {
      worker.postMessage({ type: 'frame', fs: KEYFRAME });
      asked++;
    }
  };

  /** Puts a fresh crystal of the current compound into fresh water. */
  function load() {
    run++;
    started = paused = ready = false;
    queue = [];
    asked = phase = 0;
    history = [];
    views.clear();
    select(null);
    $('d-start').disabled = true;
    worker.postMessage({ type: 'load', run, salt: salt.id, halfExtents: demo.halfExtents, temperature });
    showButton();
    showReadings();
  }

  /* ---- compound, start, new crystal ---- */
  const chooser = $('d-compound');
  for (const c of demo.compounds) {
    const label = document.createElement('label');
    label.innerHTML = `<input type="radio" name="d-compound" value="${c.id}"> <b>${c.formula}</b> <span class="muted">${c.name}</span>`;
    label.firstChild.addEventListener('change', () => choose(c.id));
    chooser.append(label);
  }
  function choose(id) {
    compound = demo.compounds.find(c => c.id === id);
    salt = getSalt(id);
    for (const input of chooser.querySelectorAll('input')) input.checked = input.value === id;
    $('d-description').textContent = compound.description;
    $('d-ion-key').innerHTML = [salt.cation, salt.anion].map(i => IONS[i])
      .map(i => `<i style="background:${i.color}"></i>${i.name.toLowerCase()}, ${i.formula}`).join('<br>');
    load();
  }
  const showButton = () => { $('d-start').textContent = !started ? 'Start' : paused ? 'Resume' : 'Pause'; };
  $('d-start').addEventListener('click', () => {
    if (started) paused = !paused;
    started = true;
    showButton();
    showReadings();
  });
  $('d-restart').addEventListener('click', load);

  /* ---- temperature and speed ---- */
  const chips = [...root.querySelectorAll('[data-temperature]')];
  function setTemperature(T) {
    temperature = T;
    $('d-temperature').value = T;
    $('d-temperature-value').textContent = `${T} K (${T - 273} °C)`;
    for (const chip of chips) chip.classList.toggle('active', Number(chip.dataset.temperature) === T);
    worker.postMessage({ type: 'temperature', temperature: T });
  }
  $('d-temperature').addEventListener('input', () => setTemperature(Number($('d-temperature').value)));
  for (const chip of chips) chip.addEventListener('click', () => setTemperature(Number(chip.dataset.temperature)));
  const showSpeed = () => { $('d-speed-value').textContent = `${speed} ps per second`; };
  $('d-speed').addEventListener('input', () => {
    speed = Number((10 ** Number($('d-speed').value)).toPrecision(2));
    showSpeed();
  });

  /* ---- selecting an ion ---- */
  function select(ion) {
    selected = ion;
    showCard();
  }
  const pick = e => sceneCtx.rayFromClient(e.clientX, e.clientY).intersectObjects(views.ionMeshes, false)[0]?.object.userData.ion ?? null;
  const canvas = sceneCtx.renderer.domElement;
  let press = null;
  canvas.addEventListener('pointerdown', e => { press = sceneCtx.active && e.button === 0 ? { x: e.clientX, y: e.clientY } : null; });
  canvas.addEventListener('pointerup', e => {
    if (press && Math.hypot(e.clientX - press.x, e.clientY - press.y) < 4) select(pick(e)); // a click, not a turn of the view
    press = null;
  });
  window.addEventListener('keydown', e => { if (sceneCtx.active && e.key === 'Escape') select(null); });

  /* ---- readings ---- */
  function setCaption(title, text) {
    caption.querySelector('.caption-title').textContent = title;
    caption.querySelector('.caption-text').textContent = text;
  }

  function showReadings() {
    const total = salt.ions.length;
    const now = ready ? analyseSolution(salt, shown, waterCount) : null;
    if (now) {
      history.push(now.hydration);
      if (history.length > AVERAGE_OVER) history.shift();
    }
    const free = now?.free ?? 0;
    $('d-count').textContent = free;
    $('d-summary').textContent = `of ${total} ions are free${ready ? ` · ${(to.time / 1000).toFixed(1)} ps` : ''}`;
    for (const state of Object.keys(STATES)) $('d-bar').querySelector(`.${state}`).style.width = `${((now?.[state] ?? 0) / total) * 100}%`;
    $('d-table').innerHTML = `<tr><th>Ion</th><th>Free</th><th>H₂O around each</th></tr>${[salt.cation, salt.anion].map(id => {
      const mine = now?.ions.filter(i => i.id === id) ?? [];
      const water = history.length ? (history.reduce((s, h) => s + h[id], 0) / history.length).toFixed(1) : '–';
      return `<tr><td><b>${IONS[id].formula}</b></td><td>${mine.filter(i => i.state === 'free').length} of ${salt.ions.filter(i => i.id === id).length}</td><td>${water}</td></tr>`;
    }).join('')}`;
    showCard(now);
    if (!ready) setCaption('Preparing', 'Filling the chamber with water…');
    else if (!started) setCaption('Ready', `A tiny crystal of ${compound.formula} in water. Press Start to let its ions move.`);
    else if (free === total) setCaption('Dissolved', 'Every ion is on its own, wrapped in water: it is hydrated. O atoms face the positive ions, H atoms the negative ones. Click an ion to see its shell. Ions may still meet again for a moment.');
    else if (!compound.soluble) setCaption('The crystal holds', 'Water molecules line up with the ions on the surface, but the ions attract each other more strongly than water attracts them. Heat it, or compare it with NaCl.');
    else if (free === 0) setCaption('Water attacks the crystal', 'Water molecules turn their O atoms (δ−) to the positive ions and their H atoms (δ+) to the negative ones, and pull at them.');
    else setCaption('Dissolving', `${free} of ${total} ions ${free === 1 ? 'has' : 'have'} left. Water molecules take the place of the lost neighbours and keep the ions apart.`);
  }

  function showCard(now = ready ? analyseSolution(salt, shown, waterCount) : null) {
    const ion = selected !== null && now ? now.ions[selected] : null;
    if (!ion) {
      card.style.removeProperty('--el-color');
      card.innerHTML = '<p class="muted small">Click an ion to see its water shell</p>';
      return;
    }
    const { formula, name, color, charge } = IONS[ion.id];
    card.style.setProperty('--el-color', color);
    card.innerHTML = `
      <div class="card-head"><span class="card-symbol">${formula}</span>
        <span><strong>${name}</strong><br><span class="muted">${STATES[ion.state]}</span></span></div>
      <dl class="kv">
        <dt>Water molecules around it</dt><dd>${ion.water}</dd>
        <dt>Mean distance to O</dt><dd>${ion.distance === null ? '–' : `${ion.distance.toFixed(2)} Å`}</dd>
      </dl>
      <p class="card-note">${charge > 0 ? 'Water turns its O atoms (δ−) towards this positive ion.' : 'Water turns one of its H atoms (δ+) towards this negative ion.'}</p>`;
  }

  /* ---- animation ---- */
  function draw(dt) {
    views.update(shown, shellOf(salt, shown, waterCount, selected), selected, dt);
  }
  sceneCtx.onFrame(dt => {
    if (!ready) return;
    if (started && !paused) {
      ask();
      phase += (dt * speed * 1000) / KEYFRAME;
      while (phase >= 1 && queue.length) {
        from = to;
        to = queue.shift();
        phase -= 1;
      }
      phase = Math.min(phase, 1); // the worker is behind: wait instead of catching up later
      for (let k = 0; k < shown.length; k++) shown[k] = from.sites[k] + (to.sites[k] - from.sites[k]) * phase;
      sinceReadout += dt;
      if (sinceReadout >= READOUT_INTERVAL) {
        sinceReadout = 0;
        showReadings();
      }
    }
    draw(dt);
  });

  $('d-speed').value = Math.log10(speed);
  showSpeed();
  setTemperature(temperature);
  choose(demo.compounds[0].id);
  return { sceneCtx, settings, views, choose, select, get state() { return { ready, started, sites: shown, waterCount, salt, time: to?.time }; } };
}
