# Implementation plan — Electron Bonds demo tool

## Decisions (agreed 2026-12-14)

| Topic | Decision |
|---|---|
| Rendering | Three.js (r170), vendored in `vendor/`, ES modules + import map, no build step |
| Scientific fidelity | Qualitative model: real hydrogen-like orbital shapes, VSEPR geometry, simple classical force field. No ab-initio / Hückel. |
| UI language | English only in stage 1 (no i18n layer yet) |
| Target devices | Desktop only (mouse + keyboard) |

Run locally: `npm run serve` (or `python3 -m http.server 8000`) and open <http://localhost:8000>.
ES modules do not load from `file://`, so a static server is required.
Tests: `npm test` (Node's built-in test runner; covers the DOM-free `core/`, `chem/`, `sim/` modules).

## Architecture

```
index.html                 – layout + import map
css/style.css
vendor/                    – three.module.js, OrbitControls, CSS2DRenderer
js/main.js                 – bootstrap: model + scene + UI, loads a demo
js/core/events.js          – tiny event emitter
js/core/model.js           – chamber state: atoms, selection (DOM/Three-free)
js/data/elements.js        – element data: radius, CPK color, EN, valence, configuration
js/chem/orbitals.js        – (M2) wavefunctions, hybrids, probability-boundary thresholds
js/chem/isosurface.js      – surface nets: closed triangle mesh of a scalar field's zero level
js/chem/orbitalMeshes.js   – orbital boundary surfaces and σ/π overlap volumes (pure, worker-safe)
js/chem/bonding.js         – (M3) valence bookkeeping, bond perception, bond order, σ/π count
js/chem/geometry.js        – (M3) VSEPR target angles, bond lengths
js/chem/liveOrbitals.js    – (M5) orbital directions that follow the moving atoms
js/sim/forcefield.js       – (M5) Morse bonds, angles with lone-pair squeeze, twist barriers, walls
js/sim/simulation.js       – (M5) Langevin dynamics (BAOAB), bond breaking, twisting by hand
js/render/motion.js        – (M5) runs the simulation and keeps model, orbitals and labels in step
js/ui/motionPanel.js       – (M5) temperature, speed, live angles, twist test with energy curve
js/sim/fields.js           – (M6) uniform / point-charge / random (Ornstein–Uhlenbeck) fields
js/render/scene.js         – renderer, camera, orbit controls, chamber
js/render/atomViews.js     – sphere meshes + labels synced with the model
js/render/orbitalSurfaces.js – orbital and overlap meshes, rim-lit transparent shader, crossfades
js/render/meshWorkers.js   – Web Worker pool (js/workers/meshWorker.js) that builds the meshes
js/render/fieldViz.js      – (M6) field arrows / lines
js/ui/palette.js           – element palette, drag-n-drop + click-to-add
js/ui/interaction.js       – picking, dragging atoms, keyboard shortcuts
js/ui/panel.js             – buttons, toggles, info card
js/demos/registry.js       – demo registry (future: ionic, hydrogen, metallic, coordination)
js/demos/sigmaPi.js        – stage-1 demo config: elements, presets, texts
tests/                     – node --test unit tests
```

Units: 1 scene unit = 1 Å.

Placement rule: the mouse only places/drags atoms in the horizontal XZ plane (`ChamberModel` option
`lockY`, overlaps resolved horizontally). Physics in later milestones may move atoms in 3D.

## Milestones

| # | Milestone | Deliverable | Status |
|---|---|---|---|
| M0 | Skeleton | Chamber, camera orbit, layout, empty panel | ✅ |
| M1 | Atoms | Palette, drag-n-drop, dragging restricted to the XZ plane (y = 0 grid), delete, reset, atom info card, size modes | ✅ |
| M2 | Orbitals | Orbitals per element (s, p), per-orbital toggles, boundary % and opacity sliders | ✅ |
| M3 | Bonding engine | `bonding.js` + `geometry.js` with unit tests for all presets; suitability feedback; Start shows the analysis + dashed bond preview; examples menu | ✅ |
| M4 | Start sequence | Staged animation with captions: hybridization crossfade → atoms move into geometry, σ overlap (yellow) → π overlap (magenta); Replay / Skip / Back to placement | ✅ |
| M5 | Dynamics | Force field, temperature slider, twist test (C–C rotates, C=C resists) | ✅ |
| M6 | External fields | Random field, placeable ± charges, uniform field, polarization, field arrows | |
| M7 | Polish | Presets menu, legend, tooltips, help overlay, performance pass | |

M4 completes the stage-1 goal ("choose atoms, place them, click Start, see what happens").

## Key mechanisms

- **Orbital surfaces**: each orbital is the closed surface |ψ|² = t enclosing a chosen share of
  the probability (textbook "boundary surface"; slider 50–95 %, default 90 %). ψ is hydrogen-like
  (Slater effective charge, real spherical harmonics, sp/sp²/sp³ hybrids); t is found by sampling
  |ψ|² exactly (rejection sampling) and taking the density at the enclosed fraction. The mesh is
  extracted by surface nets in Web Workers, built once per shape in a canonical orientation and
  rotated into place. Shading is semi-transparent "glass": faint face-on, strong rim at the
  silhouette, so the boundary is clear and inner orbitals stay visible. Opacity encodes occupancy
  (2 e⁻ full, 1 e⁻ ~⅔, empty faint). Colors: s cyan, pₓ/pᵧ/p_z red/green/blue (matches the axis
  gizmo), inner shell grey; optional phase coloring (ψ > 0 blue, ψ < 0 orange).
- **Orbitals in the molecule** (`chem/bondedOrbitals.js`): spⁿ hybrids a·s + b·p(dir) along the
  σ domains of the geometry frame (bonds, lone pairs, unpaired electrons), pure p for π bonds
  (partner signs aligned so positive lobes overlap), pure s/p for terminal atoms, core unchanged.
  Each bond orbital holds this atom's 1 electron; tests check electron counts and lobe directions.
- **Overlap volumes** (`chem/orbitalMeshes.js`): for each σ/π partner pair, the surface of the
  overlap density ψA·ψB enclosing 60 % of its positive part, in its own color (σ yellow, π
  magenta). ψA·ψB is where bonding density builds up and is positive only where phases match, so
  σ gives a lens between the nuclei and π two "sausages" above and below the bond axis (tested).
  Built once for the final geometry and faded in as the atoms arrive. Independent of the
  boundary-% slider. σ volumes are clipped so each atom's surroundings are shared out between its
  σ bonds (a point goes to the bond whose axis is angularly closest), like ELF bond basins: two
  bonds on one atom (H₂O, CH₄…) meet along a plane instead of crossing, which students would
  misread as the bonds sharing electrons. Unclipped, water's O–H lenses shared ~8 % of their
  volume next to O. π volumes stay whole: two π bonds together really form a cylindrical ring.
- **Start sequence** (`render/bondingSequence.js`): atomic → bonded orbitals crossfade (instead of
  per-point morphing: no meaningful point correspondence exists), atoms then move on straight
  eased paths to the target geometry (molecules shifted inside the chamber), then π overlap is
  revealed. The simulation moves atoms via `model.setPositions`, which is not a student edit;
  any student edit clears the result and restores atomic orbitals. Start takes a few ms on the
  main thread; meshes arrive from the workers during the first step.
- **Bond perception on Start** (`chem/bonding.js`): atoms with valence ≥ 2 form a backbone
  (capacity-limited minimum spanning tree by distance); H/F/Cl attach to the nearest backbone atom
  with free valence, with a local search that moves them when that leaves fewer unpaired electrons;
  remaining valence becomes π bonds (leaf-first matching, optimal on trees, max triple); leftover
  terminals pair up. All subsets of the backbone tree are tried; the winner has the fewest unpaired
  electrons → most bonds → shortest bonds relative to the placement. No bonds beyond 3.5 Å.
  Terminal atoms use a pure p orbital for σ (textbook HCl, F₂, O₂, N₂ pictures); central atoms
  hybridize by steric number. Noble gases, isolated atoms and radicals get explanations.
  Known limitations: no rings, no formal charges/resonance (e.g. ozone, CO are shown as radicals).
- **Target geometry** (`chem/geometry.js`): VSEPR-ideal angles (H₂O and NH₃ get 109.5°; the force
  field then squeezes them to 104.5°/107° when the motion starts), tabulated bond lengths, staggered
  single bonds, parallel π orbitals across multiple bonds. Also returns every atom's orbital frame
  (σ domains, lone pairs, π directions), which M4 uses to build hybrid orbitals.
- **Field response**: partial charges from electronegativity difference → force qE on atoms
  (dipole alignment, bond stretch); orbital surfaces shifted against the field to show polarization.
- **Dynamics** (`sim/`): starts when the Start animation finishes, at 0 K, so the student first sees
  the lone pairs squeeze the angles. Units Å, amu, kJ/mol; steps ≤ 0.5 fs; shown in slow motion
  (10–1000 fs per second). Bonds are Morse curves with the tabulated length and energy. Angle,
  planarity and twist terms are switched off smoothly as their bonds stretch, so fragments move
  freely and the same two atoms can bond again. A weak spring keeps each molecule near its place;
  overall rotation is removed unless "Let molecules tumble" is on.
- **Bond breaking**: a bond counts as broken 1.3 Å beyond its length and as re-formed below 0.45 Å.
  Its orbitals then turn into unpaired-electron orbitals and its overlap volume disappears. The
  slider goes to 10 000 K because only picoseconds are simulated; over longer times molecules
  decompose at much lower temperatures. Median time to the first break at 8000 K (9 runs): F₂ 0.55
  ps, Cl₂ 1.7 ps, N₂ and CO₂ never within 10 ps.
- **Orbitals in motion**: σ orbitals point at the neighbour, lone pairs fill the remaining hybrid
  directions, sp² p orbitals stay ⟂ the plane of their bonds, axis-only atoms follow their π
  partner. Overlap volumes are carried along rigidly (stretched along the bond) and rebuilt in a
  worker only when the two ends of a σ bond turn against each other.
- **Twist test**: the student turns one half rigidly about a bond (motion is frozen while held) and
  lets go. π bond: overlap ∝ |cos φ|, energy V·sin²φ with V = E(double) − E(single), 266 kJ/mol for
  C=C; released past 90° it settles at 180°. Allene-type chains twist about the whole chain. sp³–sp³
  bonds have a small three-fold barrier (ethane 12 kJ/mol); other single bonds turn freely.
- **Limits of the dynamics**: no new bonds between atoms that were not bonded by Start (e.g. two
  freed H atoms do not form H₂), σ and π break together when a bond is stretched, classical
  vibrations only (no zero-point motion), conjugation is ignored.

## Answer to the "Questions" section of AGENTS.md

| Control | Stage 1? | Reason |
|---|---|---|
| Temperature | yes (M5) | Cheap (Langevin thermostat); shows vibration and, via Morse potential, that weak bonds break before strong ones |
| External field strength/direction | yes (M6) | Required by spec |
| Twist about a bond | yes (M5) | Most direct demonstration of why π bonds prevent rotation |
| Display toggles (σ/π/lone pairs/core, boundary %, opacity, atom size, partial charges, dipole) | yes | Essential for reading the picture |
| Time scale / pause / single step | yes | Students need to freeze the moment of bond formation |
| Ionization (±1 charge) | stage 2 | Meaningful with MO theory (O₂⁺, N₂⁺ bond orders) — natural next demo |
| pH | no | Only meaningful in aqueous solution; belongs to acid/base or hydrogen-bond demos |
| Pressure / concentration | no | Irrelevant for single-molecule bonding |
