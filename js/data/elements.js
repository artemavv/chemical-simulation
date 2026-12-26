/**
 * Element data used by the demos.
 *
 * mass — standard atomic weight, amu
 * covalentRadius — single-bond covalent radius, pm (Cordero et al. 2008; C uses sp3 value)
 * electronegativity — Pauling scale; null for noble gases that form no covalent bonds here
 * valenceElectrons — electrons in the outer shell
 * valence — typical number of covalent bonds formed (0 for noble gases)
 * valenceShell — principal quantum number of the outer shell
 * color — CPK/Jmol color
 */
export const ELEMENTS = {
  H:  { symbol: 'H',  name: 'Hydrogen', Z: 1,  mass: 1.008,  covalentRadius: 31,  electronegativity: 2.20, valenceElectrons: 1, valence: 1, valenceShell: 1, configuration: '1s¹',             color: '#ffffff' },
  He: { symbol: 'He', name: 'Helium',   Z: 2,  mass: 4.003,  covalentRadius: 28,  electronegativity: null, valenceElectrons: 2, valence: 0, valenceShell: 1, configuration: '1s²',             color: '#d9ffff' },
  C:  { symbol: 'C',  name: 'Carbon',   Z: 6,  mass: 12.011, covalentRadius: 76,  electronegativity: 2.55, valenceElectrons: 4, valence: 4, valenceShell: 2, configuration: '[He] 2s² 2p²',    color: '#909090' },
  N:  { symbol: 'N',  name: 'Nitrogen', Z: 7,  mass: 14.007, covalentRadius: 71,  electronegativity: 3.04, valenceElectrons: 5, valence: 3, valenceShell: 2, configuration: '[He] 2s² 2p³',    color: '#3050f8' },
  O:  { symbol: 'O',  name: 'Oxygen',   Z: 8,  mass: 15.999, covalentRadius: 66,  electronegativity: 3.44, valenceElectrons: 6, valence: 2, valenceShell: 2, configuration: '[He] 2s² 2p⁴',    color: '#ff0d0d' },
  F:  { symbol: 'F',  name: 'Fluorine', Z: 9,  mass: 18.998, covalentRadius: 57,  electronegativity: 3.98, valenceElectrons: 7, valence: 1, valenceShell: 2, configuration: '[He] 2s² 2p⁵',    color: '#90e050' },
  Ne: { symbol: 'Ne', name: 'Neon',     Z: 10, mass: 20.18,  covalentRadius: 58,  electronegativity: null, valenceElectrons: 8, valence: 0, valenceShell: 2, configuration: '[He] 2s² 2p⁶',    color: '#b3e3f5' },
  Cl: { symbol: 'Cl', name: 'Chlorine', Z: 17, mass: 35.45,  covalentRadius: 102, electronegativity: 3.16, valenceElectrons: 7, valence: 1, valenceShell: 3, configuration: '[Ne] 3s² 3p⁵',    color: '#1ff01f' },
};

/** Van der Waals radii, Å (Bondi 1964; H: Rowland & Taylor 1996): the real size of an atom towards other molecules. */
export const VDW_RADIUS = { H: 1.10, N: 1.55, O: 1.52 };

export function getElement(symbol) {
  const el = ELEMENTS[symbol];
  if (!el) throw new Error(`Unknown element: ${symbol}`);
  return el;
}

/** Covalent radius in Å (scene units). */
export function radiusAngstrom(symbol) {
  return getElement(symbol).covalentRadius / 100;
}
