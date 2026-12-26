import { registerDemo } from './registry.js';

const P = (id, name, teaches, temperature, molecules) => ({ id, name, teaches, temperature, molecules });
const at = (species, x, z) => ({ species, position: [x, 0, z] });
/** n molecules, cycling through `species`, on free spots around the centre. */
const crowd = (n, ...species) => Array.from({ length: n }, (_, k) => ({ species: species[k % species.length] }));

export const hydrogenDemo = {
  id: 'hydrogen',
  title: 'Hydrogen bonds',
  description:
    'In O–H and N–H bonds the shared electrons sit closer to O or N, which leaves the H atom slightly ' +
    'positive (δ+). It is attracted to a lone pair of O or N on a neighbouring molecule: a hydrogen bond. ' +
    'Ions attract the same lone pairs even more strongly, by their full charge. ' +
    'Add water, ammonia, Na⁺ or Ca²⁺, then press Start.',
  molecules: ['H2O', 'NH3', 'Na', 'Ca'],
  maxMolecules: 16,
  halfExtents: [7, 5, 5],
  startTemperature: 150,
  /** Example mixtures; without a position a molecule takes the next free spot. Orientations are random. */
  presets: [
    P('water-2', '2 × H₂O', 'one O–H···O bond', 100, [at('H2O', -2, 0), at('H2O', 2, 0)]),
    P('ammonia-2', '2 × NH₃', 'a weak N–H···N bond', 50, [at('NH3', -2, 0), at('NH3', 2, 0)]),
    P('mixed-2', 'H₂O + NH₃', 'which H atom goes where?', 100, [at('H2O', -2, 0), at('NH3', 2, 0)]),
    P('water-5', '5 × H₂O', 'a small cluster', 150, crowd(5, 'H2O')),
    P('water-12', '12 × H₂O', 'a hydrogen-bond network', 200, crowd(12, 'H2O')),
    P('ammonia-12', '12 × NH₃', 'few lone pairs, few bonds', 200, crowd(12, 'NH3')),
    P('mixed-12', '6 × H₂O + 6 × NH₃', 'ammonia in water', 200, crowd(12, 'H2O', 'NH3')),
    P('hydrated-ca', 'Hydrated Ca ion', 'Ca²⁺ in a shell of water', 300, [at('Ca', 0, 0), ...crowd(14, 'H2O')]),
  ],
};

registerDemo(hydrogenDemo);
