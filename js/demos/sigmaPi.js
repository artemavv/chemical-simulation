import { registerDemo } from './registry.js';

export const sigmaPiDemo = {
  id: 'sigma-pi',
  title: 'σ- and π-bonds',
  description:
    'Covalent bonds form when atomic orbitals overlap. Head-on overlap along the line between ' +
    'two nuclei gives a σ-bond; side-by-side overlap of parallel p orbitals gives a π-bond. ' +
    'Place atoms into the chamber, then press Start.',
  // Palette order; He is included on purpose as an example of an unsuitable atom.
  elements: ['H', 'C', 'N', 'O', 'F', 'Cl', 'He'],
  maxAtoms: 12,
  halfExtents: [7, 5, 5],
};

registerDemo(sigmaPiDemo);
