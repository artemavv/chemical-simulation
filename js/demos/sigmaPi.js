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
  presets: [],
  startPreset: 'hcn', // chamber contents when the mode opens: H, C, N (one σ bond, then σ + 2π)
};

/**
 * Example molecules. Layouts are loose "student-like" placements on the y = 0 work plane,
 * given as [symbol, x, z] in Å; Start turns them into the real 3D geometry.
 */
const P = (id, name, teaches, atoms) => ({ id, name, teaches, atoms: atoms.map(([symbol, x, z]) => ({ symbol, position: [x, 0, z] })) });

sigmaPiDemo.presets.push(
  P('h2', 'H₂ — hydrogen', 's–s σ bond', [['H', -1, 0], ['H', 1, 0]]),
  P('hcl', 'HCl — hydrogen chloride', 's–p σ bond', [['H', -1.4, 0], ['Cl', 1, 0]]),
  P('f2', 'F₂ — fluorine', 'p–p σ bond', [['F', -1, 0], ['F', 1, 0]]),
  P('cl2', 'Cl₂ — chlorine', 'p–p σ bond (3p)', [['Cl', -1.3, 0], ['Cl', 1.3, 0]]),
  P('o2', 'O₂ — oxygen', 'σ + π (double bond)', [['O', -1, 0], ['O', 1, 0]]),
  P('n2', 'N₂ — nitrogen', 'σ + 2π (triple bond)', [['N', -1, 0], ['N', 1, 0]]),
  P('h2o', 'H₂O — water', 'sp³ oxygen, two lone pairs', [['O', 0, 0], ['H', -1.4, 1.1], ['H', 1.4, 1.1]]),
  P('nh3', 'NH₃ — ammonia', 'sp³ nitrogen, one lone pair', [['N', 0, 0], ['H', -1.5, 0.9], ['H', 1.5, 0.9], ['H', 0, -1.7]]),
  P('ch4', 'CH₄ — methane', 'sp³ carbon, four σ bonds', [['C', 0, 0], ['H', -1.7, 0], ['H', 1.7, 0], ['H', 0, -1.7], ['H', 0, 1.7]]),
  P('c2h6', 'C₂H₆ — ethane', 'C–C single bond: free rotation', [
    ['C', -1, 0], ['C', 1, 0],
    ['H', -2.6, 0], ['H', -1.6, 1.5], ['H', -1.6, -1.5],
    ['H', 2.6, 0], ['H', 1.6, 1.5], ['H', 1.6, -1.5]]),
  P('c2h4', 'C₂H₄ — ethene', 'C=C: sp², σ + π, planar', [
    ['C', -1, 0], ['C', 1, 0], ['H', -2, 1.4], ['H', -2, -1.4], ['H', 2, 1.4], ['H', 2, -1.4]]),
  P('c2h2', 'C₂H₂ — ethyne', 'C≡C: sp, σ + 2π, linear', [['H', -2.8, 0], ['C', -1, 0], ['C', 1, 0], ['H', 2.8, 0]]),
  P('co2', 'CO₂ — carbon dioxide', 'two C=O, perpendicular π bonds', [['O', -2, 0], ['C', 0, 0], ['O', 2, 0]]),
  P('hcn', 'HCN — hydrogen cyanide', 'C≡N triple bond', [['H', -2.6, 0], ['C', -1, 0], ['N', 1, 0]]),
  P('ch2o', 'CH₂O — methanal', 'C=O double bond, sp² carbon', [['C', 0, 0], ['O', 2, 0], ['H', -1.2, 1.4], ['H', -1.2, -1.4]]),
);

registerDemo(sigmaPiDemo);
