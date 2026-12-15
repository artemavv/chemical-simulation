# Electron bonds demo tool

This project build a helper tool for university students to get familiar with different types of electron bonds.
Each type of bond will have its own demo, allowing students to simulate different atoms and their bonds.

## Features shared by all demos

- atoms that can be placed by the student into simulation chamber  (drag-n-drop)
  - mouse placement and dragging of atoms is restricted to the horizontal XZ plane (y = 0 work-plane grid);
    simulation (bond geometry, fields) may still move atoms in full 3D
- atoms/molecules can be rotated by mouse in 3D space
= each atom is depicted by a sphere of suitable diameter
- electron orbitals are depicted as semi-transparent 3D volumes with a clear boundary
  (boundary surface enclosing a chosen share of the electron probability, default 90 %)
- areas of orbital intersections have different colors
- a student can select several suitable atoms for the specified type of bond
- a student can enable random influence of external electric fields to see how molecule reacts to them and changes its form
- a student can also  place sources of external electric fields

## Tech stack

- javascript + html, rendering inside browser window
- Three.js (vendored in `vendor/`, loaded via import map), no build step
- qualitative physical model (real orbital shapes, VSEPR geometry, simple classical force field)
- UI in English only (stage 1); desktop only (mouse + keyboard)
- run: `npm run serve`, open http://localhost:8000 (ES modules need a server, not `file://`)
- tests: `npm test` — keep `js/core`, `js/chem`, `js/sim` free of DOM/Three.js so they stay testable in Node
- implementation plan and milestone status: see `PLAN.md`

## First stage

- demo of sigma-bonds and pi-bonds: student can choose one of several suitable atoms, place them into simulation chamber, click "Start" and see what happens.

## Questions

- which controls would be useful for more informative simulation? do we need temperature settings, ionization settings, background pH, etc?
  - answered in `PLAN.md` ("Answer to the Questions section"): temperature yes, ionization in stage 2, pH not for this demo 
