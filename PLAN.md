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
js/sim/forcefield.js       – (M5) Morse bonds, angle springs, π torsion, Coulomb
js/sim/integrator.js       – (M5) velocity-Verlet + Langevin thermostat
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
| M5 | Dynamics | Force field, temperature slider, twist test (C–C rotates, C=C resists) | |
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
- **Target geometry** (`chem/geometry.js`): VSEPR-ideal angles (H₂O and NH₃ get 109.5°, not the real
  104.5°/107°: the M5 force field can add lone-pair compression), tabulated bond lengths, staggered
  single bonds, parallel π orbitals across multiple bonds. Also returns every atom's orbital frame
  (σ domains, lone pairs, π directions), which M4 uses to build hybrid orbitals.
- **Field response**: partial charges from electronegativity difference → force qE on atoms
  (dipole alignment, bond stretch); orbital surfaces shifted against the field to show polarization.
- **Twist test**: user rotates one half of a molecule about a bond: free for σ-only, restoring
  torque and fading π overlap for double/triple bonds.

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
