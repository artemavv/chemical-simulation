import { Emitter } from '../core/events.js';
import { bondedOrbitals, partnerOrbital } from '../chem/bondedOrbitals.js';
import { getElement } from '../data/elements.js';

/** Step durations in seconds. */
const DURATION = { hybridize: 1.8, sigma: 2.4, pi: 1.6 };
const SIGMA_REVEAL_FROM = 0.65; // fraction of the σ step after which the σ overlap fades in

const ease = t => (t < 0.5 ? 2 * t * t : 1 - (-2 * t + 2) ** 2 / 2);
const clamp01 = t => Math.min(1, Math.max(0, t));

const HYBRID_TEXT = {
  sp: (n, s) => `${s}: ${n}s + one ${n}p → two sp hybrids (180° apart); two ${n}p orbitals stay unhybridized`,
  sp2: (n, s) => `${s}: ${n}s + two ${n}p → three sp² hybrids (120° apart); one ${n}p orbital stays unhybridized`,
  sp3: (n, s) => `${s}: ${n}s + three ${n}p → four sp³ hybrids (109.5° apart)`,
};

/**
 * The Start animation:
 *  1. hybridization — atomic orbitals crossfade into the orbitals the atoms use in the molecule
 *  2. σ bonds — atoms move into the molecule's geometry; head-on overlap turns yellow
 *  3. π bonds — side-by-side overlap of parallel p orbitals turns magenta
 * Captions explain each step; afterwards Replay / Back to placement are offered.
 *
 * Events: 'started' — the animation begins (also on replay); 'finished' — the molecule is complete.
 */
export class BondingSequence extends Emitter {
  #steps = [];
  #step = -1;
  #t = 0;
  #running = false;

  constructor({ sceneCtx, model, session, clouds, captionEl }) {
    super();
    this.model = model;
    this.session = session;
    this.clouds = clouds;
    this.captionEl = captionEl;
    session.on('analysis', analysis => (analysis ? this.#start() : this.#abort()));
    sceneCtx.onFrame(dt => this.#tick(dt));
  }

  get running() { return this.#running; }

  /** Jump to the final state. */
  skip() {
    if (!this.#running) return;
    this.#apply(this.#steps.length, 0);
    this.#finish();
  }

  /** Put the atoms back where the student placed them and play again. */
  replay() {
    if (!this.session.analysis) return;
    this.emit('started');
    this.model.setPositions(this.session.startPositions);
    this.#start(); // rebuilds the orbitals: the simulation may have turned them or broken bonds
  }

  /** Undo the bonding: atoms go back to the student's placement, orbitals become atomic again. */
  backToPlacement() {
    if (!this.session.analysis) return;
    this.model.setPositions(this.session.startPositions);
    this.session.clear();
  }

  #start() {
    const { analysis, geometry } = this.session;
    if (!analysis.ok) {
      this.#caption({ title: 'No bonds formed', text: 'See the explanations in the panel on the right.', buttons: [] });
      this.#running = false;
      return;
    }
    const symbols = new Map(this.model.atoms.map(a => [a.id, a.symbol]));
    const orbitals = bondedOrbitals(analysis, geometry, symbols);
    this.orbitals = orbitals;
    this.clouds.setBonded(orbitals, (id, orb) => partnerOrbital(orbitals, id, orb));
    this.clouds.buildOverlaps(geometry.positions); // overlap volumes at the final geometry
    this.#steps = ['hybridize', 'sigma', ...(analysis.pi > 0 ? ['pi'] : [])];
    this.#begin();
  }

  #begin() {
    this.#apply(0, 0);
    this.#step = 0;
    this.#t = 0;
    this.#running = true;
    this.#showStepCaption();
  }

  #abort() {
    this.#running = false;
    this.#step = -1;
    this.clouds.clearBonded();
    this.#caption(null);
  }

  #tick(dt) {
    if (!this.#running) return;
    this.#t += dt;
    const id = this.#steps[this.#step];
    if (this.#t >= DURATION[id]) {
      this.#apply(this.#step, 1);
      this.#step++;
      this.#t = 0;
      if (this.#step >= this.#steps.length) return this.#finish();
      this.#showStepCaption();
      return;
    }
    this.#apply(this.#step, this.#t / DURATION[id]);
  }

  /** Sets everything for `progress` (0..1) through step index `step` (steps before it are complete). */
  #apply(step, progress) {
    const done = name => this.#steps.indexOf(name) < step;
    const at = name => (this.#steps[step] === name ? ease(clamp01(progress)) : done(name) ? 1 : 0);
    const h = at('hybridize');
    const s = at('sigma');
    // The overlap volumes are built for the final geometry, so they fade in as the atoms arrive.
    const sigmaReveal = this.#steps[step] === 'sigma'
      ? ease(clamp01((progress - SIGMA_REVEAL_FROM) / (1 - SIGMA_REVEAL_FROM))) : done('sigma') ? 1 : 0;
    this.clouds.setStage({ atomicFade: 1 - h, bondedFade: h, sigma: sigmaReveal, pi: at('pi') });
    const { startPositions, geometry } = this.session;
    const positions = new Map();
    for (const [id, from] of startPositions) {
      const to = geometry.positions.get(id) ?? from;
      positions.set(id, from.map((v, k) => v + (to[k] - v) * s));
    }
    this.model.setPositions(positions);
  }

  #finish() {
    this.#running = false;
    const { analysis } = this.session;
    const squeezed = [...analysis.atoms.values()].some(a => a.hybridization === 'sp3' && a.lonePairs > 0 && a.neighbors.length > 1);
    const pieces = analysis.molecules.filter(m => !m.isolated).map(m => m.formula).join(', ');
    this.#caption({
      title: `Bonded: ${analysis.sigma} σ${analysis.pi ? ` + ${analysis.pi} π` : ''} bond${analysis.sigma + analysis.pi > 1 ? 's' : ''}`,
      text: `${pieces}. Rotate the view to look at the overlap regions: ` +
        `yellow = σ (head-on)${analysis.pi ? ', magenta = π (side by side)' : ''}. ` +
        `${squeezed ? 'Lone pairs take up more room than bonds, so they squeeze the bond angles below 109.5°. ' : ''}` +
        'Use Motion in the panel to set the molecule moving. Dragging an atom breaks the bonds.',
      buttons: [['Replay', () => this.replay()], ['Back to placement', () => this.backToPlacement()]],
    });
    this.emit('finished');
  }

  #showStepCaption() {
    const { analysis } = this.session;
    const id = this.#steps[this.#step];
    const number = this.#step + 1;
    const skip = [['Skip', () => this.skip()]];
    if (id === 'hybridize') {
      const lines = new Set();
      for (const a of analysis.atoms.values()) {
        const text = HYBRID_TEXT[a.hybridization];
        if (text) lines.add(text(getElement(a.symbol).valenceShell, a.symbol));
      }
      const terminal = [...analysis.atoms.values()].filter(a => a.hybridization === 'p').map(a => a.symbol);
      if (terminal.length) lines.add(`${[...new Set(terminal)].join(', ')}: no hybridization; the σ bond uses a p orbital pointing at the partner`);
      if ([...analysis.atoms.values()].some(a => a.hybridization === 's')) lines.add('H: uses its 1s orbital');
      this.#caption({
        title: `Step ${number} · Orbitals prepare to bond`,
        text: 'Each atom\'s valence orbitals take the shape they will have in the molecule.',
        list: [...lines],
        buttons: skip,
      });
    } else if (id === 'sigma') {
      this.#caption({
        title: `Step ${number} · σ bonds`,
        text: 'The atoms move together. Orbitals pointing at each other overlap head-on, along the line ' +
          'between the nuclei: the yellow volume, inside both orbitals, holds the shared electron pair of a σ bond.',
        buttons: skip,
      });
    } else {
      this.#caption({
        title: `Step ${number} · π bonds`,
        text: 'Parallel p orbitals, perpendicular to the bond axis, overlap side by side above and below it ' +
          '(magenta volumes). π overlap is smaller than σ overlap, and it prevents rotation around the bond.',
        buttons: skip,
      });
    }
  }

  #caption(content) {
    const el = this.captionEl;
    if (!content) {
      el.hidden = true;
      el.innerHTML = '';
      return;
    }
    el.hidden = false;
    el.innerHTML = `
      <div class="caption-title">${content.title}</div>
      <div class="caption-text">${content.text}</div>
      ${content.list?.length ? `<ul>${content.list.map(l => `<li>${l}</li>`).join('')}</ul>` : ''}
      <div class="caption-buttons"></div>`;
    const row = el.querySelector('.caption-buttons');
    for (const [label, fn] of content.buttons) {
      const b = document.createElement('button');
      b.type = 'button';
      b.className = 'btn btn-small';
      b.textContent = label;
      b.addEventListener('click', fn);
      row.appendChild(b);
    }
  }
}
