import { registerDemo } from './registry.js';

/**
 * Protein structures: secondary structures of a poly-alanine backbone, one at a time. Each
 * structure has its own chamber; the controls are shared.
 */
export const alphaHelixStructure = {
  id: 'alpha-helix',
  title: 'α-helix',
  kind: 'helix',
  description:
    'A short protein chain (poly-alanine) folded into an α-helix, the most common secondary structure ' +
    'of proteins. The backbone winds into a right-handed spiral, and the C=O group of every amino acid ' +
    'forms a hydrogen bond with the N–H group four amino acids further along, on the next turn of the ' +
    'spiral. These bonds run almost parallel to the axis and hold the helix together. Heat the chain to see ' +
    'them break.',
  note: 'Only the secondary structure is shown: one helix, without the folding of a whole protein. ' +
    'Side chains are cut back to Cβ (alanine), and H atoms on carbon are left out.',
  residues: 11,
  halfExtents: [11, 5, 5],
  restoreLabel: 'Restore helix',
  traceLabel: 'backbone spiral (through Cα)',
  tableNote: 'Numbers are amino acids, counted from the N-terminus. Point at a row to find the bond.',
};

const sheetNote =
  'Three short strands (A, B, C) of five alanines. In a protein they would be joined by loops; here ' +
  'each loop is only a thin grey line that keeps its strands from drifting apart. Side chains are cut ' +
  'back to Cβ, and H atoms on carbon are left out.';

export const parallelSheetStructure = {
  id: 'beta-parallel',
  title: 'β-sheet, parallel',
  kind: 'sheet',
  parallel: true,
  description:
    'Stretched-out stretches of protein chain (β-strands) lying side by side form a β-sheet. Here all ' +
    'strands run the same way, from N- to C-terminus (the arrows). Each N–H and C=O group points ' +
    'sideways at a neighbouring strand and forms a hydrogen bond with it. In a parallel sheet each amino acid ' +
    'bonds to two different amino acids of its neighbour, so the bonds are evenly spaced and slanted. ' +
    'They are less straight than in an antiparallel sheet, which makes the sheet less stable.',
  note: sheetNote,
  strands: 3,
  residues: 5,
  halfExtents: [12, 8.5, 6],
  restoreLabel: 'Restore sheet',
  traceLabel: 'strand (through Cα), arrow towards the C-terminus',
  tableNote: 'A1–C5: strand and amino acid, counted from the N-terminus. Point at a row to find the bond.',
};

export const antiparallelSheetStructure = {
  ...parallelSheetStructure,
  id: 'beta-antiparallel',
  title: 'β-sheet, antiparallel',
  parallel: false,
  description:
    'Stretched-out stretches of protein chain (β-strands) lying side by side form a β-sheet. Here ' +
    'neighbouring strands run in opposite directions (the arrows), as when a chain folds back on itself ' +
    'in a hairpin. Each N–H and C=O group points sideways at a neighbouring strand. Facing amino acids form ' +
    'pairs held by two hydrogen bonds, alternating with pairs that have none. The bonds are short and ' +
    'straight, which makes antiparallel sheets the more stable kind.',
};

export const proteinsDemo = {
  id: 'proteins',
  title: 'Protein structures',
  structures: [alphaHelixStructure, parallelSheetStructure, antiparallelSheetStructure],
  startTemperature: 90,
  startSpeed: 0.14,
  halfExtents: alphaHelixStructure.halfExtents, // the chamber of the first structure; each structure sets its own
  workPlane: false, // nothing is placed in this mode: no grid
};

registerDemo(proteinsDemo);
