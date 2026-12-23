import { registerDemo } from './registry.js';

export const alphaHelixDemo = {
  id: 'alpha-helix',
  title: 'α-helix',
  description:
    'A short protein chain (poly-alanine) folded into an α-helix, the most common secondary structure ' +
    'of proteins. The backbone winds into a right-handed spiral, and the C=O group of every amino acid ' +
    'forms a hydrogen bond with the N–H group four amino acids further along, on the next turn of the ' +
    'spiral. These bonds run almost parallel to the axis and hold the helix together. Heat the chain to see ' +
    'them break.',
  residues: 11,
  startTemperature: 90,
  startSpeed: 0.14,
  halfExtents: [11, 5, 5],
  workPlane: false, // nothing is placed in this mode: no grid
};

registerDemo(alphaHelixDemo);
