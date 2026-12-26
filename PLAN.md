# Implementation plan — Electron Bonds demo tool

## Decisions (agreed 2026-12-14)

| Topic | Decision |
|---|---|
| Rendering | Three.js (r170), vendored in `vendor/`, ES modules + import map, no build step |
| Scientific fidelity | Qualitative model: real hydrogen-like orbital shapes, VSEPR geometry, simple classical force field. No ab-initio / Hückel. |
| UI language | English only in stage 1 (no i18n layer yet) |
| Target devices | Desktop only (mouse + keyboard) |

Run locally: `npm run serve` (or `python3 serve.py 8000`; it disables browser caching so a reload always runs the latest code) and open <http://localhost:8000>.
ES modules do not load from `file://`, so a static server is required.
Tests: `npm test` (Node's built-in test runner; covers the DOM-free `core/`, `chem/`, `sim/` modules).

## Architecture

```
index.html                 – layout + import map
css/style.css
vendor/                    – three.module.js, OrbitControls, CSS2DRenderer
js/main.js                 – bootstrap: scene, mode switcher (mode kept in the address: #sigma-pi, #hydrogen, #proteins, #dissolving; old #alpha-helix links open #proteins)
js/modes/sigmaPi.js        – wires up the σ/π mode (model, views, palette, panels)
js/modes/hydrogen.js       – (H1) wires up the hydrogen-bond mode
js/modes/proteins.js       – (A1, P1) Protein structures mode: structure choice (α-helix, parallel / antiparallel β-sheet), runs the simulation, temperature, live hydrogen-bond table
js/sim/peptideSim.js       – (A2) Monte Carlo over φ/ψ at a temperature; fast builder, Kabsch overlay, bond tracker
js/sim/sheetSim.js         – (P1) β-sheets: several strands, φ/ψ + whole-strand moves, ideal sheet built by refinement, loop tethers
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
js/render/scene.js         – renderer, camera, orbit controls; per-mode layers with their own chamber and camera view
js/render/atomViews.js     – sphere meshes + labels synced with the model
js/render/orbitalSurfaces.js – orbital and overlap meshes, rim-lit transparent shader, crossfades
js/render/meshWorkers.js   – Web Worker pool (js/workers/meshWorker.js) that builds the meshes
js/render/fieldViz.js      – (M6) field arrows / lines
js/ui/palette.js           – element palette, drag-n-drop + click-to-add
js/ui/interaction.js       – picking, dragging atoms, keyboard shortcuts
js/ui/panel.js             – buttons, toggles, info card
js/data/molecules.js       – (H1) rigid H₂O and NH₃, Na⁺ and Ca²⁺ ions: geometry, charges on H atoms and lone pairs
js/core/moleculeModel.js   – (H1) molecules in the chamber (add, move, turn, remove, select)
js/sim/rigidBodies.js      – (H1) rigid-body Langevin dynamics, Coulomb + Lennard-Jones forces
js/chem/hydrogenBonds.js   – (H1) finds hydrogen bonds from the positions, with hysteresis
js/render/moleculeViews.js, hydrogenBondViews.js, moleculeMotion.js – (H1) drawing and running
js/ui/hydrogenPanel.js     – (H1) bond table, temperature, speed, display options, hints
js/demos/dissolving.js     – (D1) Dissolving config: the compounds, chamber and texts
js/modes/dissolving.js     – (D1) Dissolving mode: compound choice, keyframes from the worker, readings
js/data/salts.js           – (D1) ion and water parameters, crystal blocks
js/sim/saltWater.js        – (D1) molecular dynamics of ions + ≈ 130 rigid water molecules on flat arrays
js/workers/saltWorker.js   – (D1) runs that simulation off the main thread
js/chem/hydration.js       – (D1) which ions are free, paired or still in the crystal; water shells
js/render/saltWaterViews.js – (D1) instanced water, ions, contact lines, selection
js/demos/registry.js       – demo registry (future: ionic, metallic, coordination)
js/demos/hydrogen.js       – (H1) hydrogen-bond config: molecules, example mixtures, texts
js/demos/sigmaPi.js        – stage-1 demo config: elements, presets, texts
js/chem/peptide.js         – (A1) poly-alanine from internal coordinates, helix axis, backbone hydrogen bonds
js/render/peptideViews.js  – (A1, P1) moving ball-and-stick chains, Cα tube per chain (arrowheads for strands), loop lines, dashed hydrogen bonds, residue labels
js/demos/proteins.js       – (P1) Protein structures config: the three structures, their chambers and texts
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
| H1 | Hydrogen-bond mode | Mode switcher; H₂O and NH₃ molecules, hydrogen bonds shown as they form and break (branch `hydrogen-bonds`) | ✅ |
| A1 | α-helix mode | Poly-alanine α-helix (secondary structure only) with its i → i + 4 backbone hydrogen bonds; no placing | ✅ |
| A2 | Helix temperature | Thermal motion at a chosen temperature: ends fray, the helix unwinds when heated; speed, Pause, Restore helix | ✅ |
| D1 | Dissolving ionic compounds | NaCl, KCl, CaCl₂ and (almost insoluble) AgCl crystals in water: ions leave the crystal and gather water shells | ✅ |
| P1 | Protein structures | The α-helix mode becomes "Protein structures": α-helix, parallel and antiparallel β-sheet, same controls | ✅ |

M4 completes the stage-1 goal ("choose atoms, place them, click Start, see what happens").

## Key mechanisms

- **Orbital surfaces**: each orbital is the closed surface |ψ|² = t enclosing a chosen share of
  the probability (textbook "boundary surface"; slider 50–95 %, default 90 %). ψ is hydrogen-like
  (Slater effective charge, real spherical harmonics, sp/sp²/sp³ hybrids); t is found by sampling
  |ψ|² exactly (rejection sampling) and taking the density at the enclosed fraction. The mesh is
  extracted by surface nets in Web Workers, built once per shape in a canonical orientation and
  rotated into place. Shading is semi-transparent "glass": faint face-on, strong rim at the
  silhouette, so the boundary is clear and inner orbitals stay visible. Opacity encodes occupancy
  (2 e⁻ full, 1 e⁻ ~⅔; empty orbitals are never drawn). Colors: s cyan, pₓ/pᵧ/p_z red/green/blue (matches the axis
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

## Hydrogen-bond mode (H1)

- **Modes**: renderer, camera and chamber are shared; each mode has its own scene layer, model,
  palette and panel. A hidden mode stands still and keeps its contents.
- **Model**: nothing in the simulation "knows" about hydrogen bonds. Molecules are rigid, with
  positive charges on the H atoms, negative ones at the lone pairs, and a Lennard-Jones sphere on
  O/N; bonds form because δ+ hydrogen is drawn to a lone pair. Water is the published TIP5P model.
  Ammonia is built the same way with parameters chosen here. Best pair energies (kJ/mol): O–H···N
  −30, O–H···O −28, N–H···O −15, N–H···N −14.
- **Ions**: Na⁺ and Ca²⁺ are single charged Lennard-Jones spheres (no rotation, no H atoms, no lone
  pairs). They are not hydrogen-bonded: their charge attracts the lone pairs of O/N. Sizes chosen
  here so that ion–O ≈ 2.4 Å; Na⁺ then holds 5–6 water molecules and Ca²⁺ 7–8 (tested). The example
  "Hydrated Ca ion" is Ca²⁺ + 14 H₂O at 300 K. No counter-ions, so several ions repel each other.
  A faint glow shows each ion's field (E ∝ q/r²): it ends at equal field strength, so it is √2 times
  wider for Ca²⁺. It shows the bare ion's field, without the screening by the water around it.
  Small light-red arrows point from O atoms to an ion closer than 4 Å (`render/ionArrowViews.js`);
  they show direction only, not the strength of the force.
  Charge colours (labels and glow): red = positive, blue = negative; atoms keep their CPK colours.
- **Why rigid**: hydrogen bonds live for picoseconds, O–H vibrations for femtoseconds. 1 fs steps,
  0.16 ps shown per second by default (slider 0.1–3 ps); 16 molecules cost ≈ 75 ms of computing per ps.
- **Detection**: H···Y ≤ 2.5 Å and X–H···Y ≥ 140° to count as formed; a formed bond lasts up to
  2.9 Å / 115° so it does not flicker. One bond per H atom and one per lone pair.
- **Drawing**: cyan dashed line from H to O/N; a small cyan lens where the lone pair (90 % surface)
  reaches into the H atom's 1s cloud (60 % surface). It is deliberately small: the bond is mainly
  electrostatic. σ overlap volumes can be switched on to compare with covalent bonds.
- **Placement**: XZ-plane rule as for atoms; Shift + drag turns a molecule. Molecules can be added,
  dragged and removed while the simulation runs. A weak spring on the common centre of mass keeps
  the group in the middle without affecting relative motion.
- **Limits**: no proton transfer (no NH₄⁺/OH⁻), no polarization, ammonia does not invert, at most
  16 molecules in an empty chamber, so melting and boiling points are not those of the bulk liquids.

## α-helix mode (A1)

- **Structure**: 11 alanines built from internal coordinates (Engh & Huber bond lengths and angles,
  φ = −57°, ψ = −47°, ω = 180°), NH₃⁺ / COO⁻ ends, Cβ placed for L-amino acids. Result (tested):
  3.62 residues per turn, 1.56 Å rise, Cα radius 2.28 Å, right-handed. H atoms on carbon are left out.
- **Hydrogen bonds** are found from the positions (H···O ≤ 2.5 Å, N–H···O ≥ 120°), not listed by
  hand: exactly C=O(i) ··· H–N(i + 4), H···O 2.11 Å, N···O 3.09 Å, 165°. A β-strand gives none (tested).
- **No placing**: no palette, no dragging; the camera turns. The helix starts along x; the chamber is
  22 × 10 × 10 Å without the work-plane grid. Each mode has its own chamber and remembers its
  camera view. Pointing at a row of the bond table highlights that bond and its two residues.
- **Temperature (A2)**: Metropolis Monte Carlo over the backbone dihedrals (bond lengths and angles
  fixed) at the slider temperature; 15 000 trial moves per second at speed ×1 (≈ 8 ms per frame at
  60 fps), speed slider ×0.1–×2 (capped at 2 keyframes = 500 moves per frame). Monte Carlo steps have no real
  duration, so speed is shown as a factor, not in ps per second. Energy: Ramachandran wells
  (α, β, PPII, and a pass between α and β so the barrier is ≈ 10 kJ/mol; forbidden regions
  ≈ 21 kJ/mol), hydrogen bonds from the positions (9 kJ/mol each, smooth in distance and angle,
  any pair ≥ 3 residues apart), steric repulsion for residues ≥ 2 apart, stiff chamber walls. The
  coil wells are wider than the α well, so the unfolded chain wins at high temperature by entropy.
  Measured (3 seeds): helix bonds of 7 — 100 K: 7, 300 K: ≈ 5 (ends fray), 350 K: ≈ 1, 400 K +: < 1.
  After each frame the chain is overlaid on the previous frame (Kabsch), so it never turns or drifts
  as a whole. Slow motion: the simulation runs in keyframes of 250 moves (one frame at ×1, 60 fps)
  and the atoms are drawn easing from one keyframe to the next, each keyframe lasting 1/speed frames;
  a 50 ms smoothing (in simulation time) softens the jumps. So ×0.14 replays the ×1 picture about 7×
  slower (measured: mean atom speed 13.4 Å/s at ×1, 2.1 Å/s at ×0.14). Hydrogen bonds and the table
  use the drawn positions, so a bond appears exactly when the atoms meet on screen.
  Bonds shown with hysteresis (appear at strength 0.5, vanish below 0.15).
- **Limits**: no water, so hydrogen-bond energies are effective values and an unfolded chain refolds
  only slowly (Restore helix resets it); Monte Carlo has no real time scale; no tertiary structure,
  side chains beyond Cβ.

## Protein structures mode (P1)

- **Page**: the α-helix tab became "Protein structures" (#proteins). A Structure choice in the panel
  switches between α-helix, β-sheet parallel and β-sheet antiparallel; the controls (Start/Pause,
  temperature, speed, Restore, Reset view, bond table) are those of the α-helix and act on the
  structure shown. Each structure has its own chamber (helix 22 × 10 × 10 Å, sheets 24 × 17 × 12 Å)
  and keeps its state when another is shown; switching resets the view.
- **Sheets**: three strands A, B, C of five alanines (φ/ψ −139°/135° antiparallel, −119°/113°
  parallel), lying along x side by side along y, so the sheet faces the viewer and side chains point
  ± z. The ideal sheet is built, not typed in: each strand is laid next to the previous one (turned
  end over end if antiparallel), its offset and gap scanned, then refined by small random turns and
  shifts until its hydrogen bonds are best. Result (tested): 8 bonds each, H···O 1.8–2.0 Å,
  N–H···O > 150°; antiparallel facing pairs bonded both ways (narrow pairs) alternating with
  unbonded ones; parallel: each amino acid's N–H and C=O reach two consecutive residues of its neighbour.
  The bond table lists the bonds of this ideal sheet, by strand pair.
- **Loops**: the turns that join strands in a protein are not built. Each is a tether between the
  Cα atoms it joins (end of one strand, start of the next): free up to its ideal length + 1 Å
  (hairpin, antiparallel) or + 2 Å (crossover, parallel; ≈ 16 Å), 20 kJ/(mol·Å²) beyond. Drawn as
  thin grey curves.
- **Monte Carlo**: same energy as the helix, plus whole-strand turns and shifts (70 % φ/ψ moves,
  15 % turns, 15 % shifts, step sizes adapted to ≈ 40 % acceptance each). A φ/ψ move rebuilds the
  strand and overlays it on its old place (Kabsch). Only the terms of the moving strand are
  recomputed (cached intra-strand and strand-pair energies): 250 moves ≈ 4 ms. After each keyframe
  the whole sheet is overlaid on where it was, unless that would push atoms into the walls.
- **Calibration**: with the helix's 9 kJ/mol per hydrogen bond (and without tethers) the strands
  fall apart below room temperature, as separate peptides would. Sheet hydrogen bonds are
  12 kJ/mol: an effective value that also stands in for side-chain packing and the rest of the
  protein. Measured (4 seeds, sheet bonds of 8): antiparallel 300 K ≈ 7.6, 350 K ≈ 5.6, 400 K ≈ 0.6;
  parallel 300 K ≈ 5.9, 350 K ≈ 3.1, 400 K ≈ 0. So the antiparallel sheet is the more stable, as in real proteins.

## Dissolving mode (D1)

- **Model**: 15–18 ions and ≈ 130 rigid SPC/E water molecules, all charges interacting (no cut-off),
  soft walls, Langevin thermostat. Na⁺, K⁺, Cl⁻: Joung–Cheatham parameters; Ca²⁺, Ag⁺ chosen here.
  Nothing in the simulation "knows" about dissolving. H atoms weigh 3 amu (taken from O), which
  allows 4 fs steps without changing the equilibrium; energy drift is negligible (tested).
- **Time scale**: real crystals need nanoseconds or more. The forces between ions are scaled
  (`attraction` in `data/salts.js`): 0.92 for NaCl and KCl, 0.78 for CaCl₂, so these mostly dissolve
  within ≈ 15–60 ps at 300 K; at full strength a NaCl block of this size had lost no ion after 10 ps.
  AgCl has 1.15, standing in for its partly covalent bonds, and stays whole. So the order of
  events and the water shells are meaningful; rates and solubilities are not.
- **Water shells** at 300 K (measured): Na⁺ ≈ 6 at 2.5 Å, K⁺ ≈ 8 at 2.9 Å, Ca²⁺ ≈ 7–8 at 2.45 Å, Cl⁻ ≈ 6–7 at 3.25 Å.
- **Running**: ≈ 0.2 s of computing per ps, in a worker. It sends a keyframe every 20 fs; the page
  keeps a few in advance and draws straight-line motion between them. Default 1 ps per second.
- **Drawing**: ions at 60 % of their ionic radius; water in the first shell of an ion is bright, the
  rest small and dark so that the crystal stays visible. Clicking an ion shows only its own shell.
- **Real sizes** (also in the hydrogen-bond mode): a switch that draws O, N, H at their van der Waals
  radii and ions at their ionic radii, so neighbours touch. Molecules turn see-through, so that they do not hide the ions. Off by default.
- **Limits**: tiny crystal and little water, so a finished solution is very concentrated and ions
  meet again; no evaporation; ions cannot be placed by hand.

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
