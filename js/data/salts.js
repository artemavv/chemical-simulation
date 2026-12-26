/**
 * Ions, water and crystals of the "Dissolving ionic compounds" demo.
 *
 * Water is the published SPC/E model (three charges, one Lennard-Jones sphere on O); Na⁺, K⁺ and Cl⁻
 * use the ion parameters that Joung & Cheatham (2008) fitted to it. Ca²⁺ and Ag⁺ were chosen here to
 * give the measured ion–O distances. Lengths Å, charges e, masses amu, energies kJ/mol.
 */

/** Rigid water. Hydrogen is made heavier (O lighter): the same equilibrium, but longer time steps. */
export const WATER = {
  bondLength: 1, angle: 109.47, chargeH: 0.4238, massO: 12.015, massH: 3, sigma: 3.166, epsilon: 0.65,
};

/** Colours: Jmol, except Ca²⁺ (orange here, because Jmol's green is hard to tell from Cl⁻).
 * radius: ionic radius (Shannon, six neighbours), Å. shell: ion–O distance that still counts as the first water shell. */
export const IONS = {
  Na: { id: 'Na', formula: 'Na⁺', name: 'Sodium ion', charge: 1, mass: 22.99, radius: 1.02, color: '#ab5cf2', sigma: 2.16, epsilon: 1.475, shell: 3.2 },
  K: { id: 'K', formula: 'K⁺', name: 'Potassium ion', charge: 1, mass: 39.1, radius: 1.38, color: '#e08bd0', sigma: 2.838, epsilon: 1.798, shell: 3.6 },
  Ca: { id: 'Ca', formula: 'Ca²⁺', name: 'Calcium ion', charge: 2, mass: 40.08, radius: 1.0, color: '#ff9f43', sigma: 2.55, epsilon: 1.0, shell: 3.2 },
  Ag: { id: 'Ag', formula: 'Ag⁺', name: 'Silver ion', charge: 1, mass: 107.87, radius: 1.15, color: '#c0c0c0', sigma: 2.16, epsilon: 1.475, shell: 3.2 },
  Cl: { id: 'Cl', formula: 'Cl⁻', name: 'Chloride ion', charge: -1, mass: 35.45, radius: 1.81, color: '#1ff01f', sigma: 4.83, epsilon: 0.0535, shell: 3.9 },
};

/** Rock-salt block of nx × ny × nz ions with nearest-neighbour distance d, centred at the origin. */
function rockSalt(cation, anion, d, [nx, ny, nz]) {
  const ions = [];
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) for (let k = 0; k < nz; k++)
    ions.push({ id: (i + j + k) % 2 ? anion : cation, position: [(i - (nx - 1) / 2) * d, (j - (ny - 1) / 2) * d, (k - (nz - 1) / 2) * d] });
  return ions;
}

/** CaCl₂ (distorted rutile structure): each listed Ca²⁺ brings its own two Cl⁻, so the block is neutral. */
function calciumChloride(cells) {
  const a = [6.24, 6.43, 4.2], u = 0.275, v = 0.325;
  const ions = [];
  for (const c of cells) {
    const at = (x, y) => [(c[0] + x) * a[0], (c[1] + y) * a[1], c[2] * a[2]];
    const s = Number.isInteger(c[0]) ? 1 : -1; // the Cl–Ca–Cl line is mirrored for the ions in the middle of a cell
    ions.push({ id: 'Ca', position: at(0, 0) }, { id: 'Cl', position: at(s * u, v) }, { id: 'Cl', position: at(-s * u, -v) });
  }
  const centre = [0, 1, 2].map(k => ions.reduce((sum, i) => sum + i.position[k], 0) / ions.length);
  return ions.map(i => ({ ...i, position: i.position.map((x, k) => x - centre[k]) }));
}

/**
 * attraction: factor on the forces between ions. Real crystals dissolve in nanoseconds or longer;
 * values below 1 let it happen within the tens of picoseconds a student can watch. In AgCl a value
 * above 1 stands in for the partly covalent bonds that make it almost insoluble.
 * contact: cation–anion distance up to which the two count as touching.
 */
export const SALTS = {
  NaCl: { id: 'NaCl', cation: 'Na', anion: 'Cl', contact: 3.6, attraction: 0.92, ions: rockSalt('Na', 'Cl', 2.82, [3, 2, 3]) },
  KCl: { id: 'KCl', cation: 'K', anion: 'Cl', contact: 4.0, attraction: 0.92, ions: rockSalt('K', 'Cl', 3.15, [3, 2, 3]) },
  CaCl2: { id: 'CaCl2', cation: 'Ca', anion: 'Cl', contact: 3.6, attraction: 0.78,
    ions: calciumChloride([[0, 0, 0], [0, 0, 1], [0.5, 0.5, 0.5], [0.5, 0.5, -0.5], [1, 0, 0]]) },
  AgCl: { id: 'AgCl', cation: 'Ag', anion: 'Cl', contact: 3.6, attraction: 1.15, ions: rockSalt('Ag', 'Cl', 2.77, [3, 2, 3]) },
};

export function getSalt(id) {
  const salt = SALTS[id];
  if (!salt) throw new Error(`Unknown salt: ${id}`);
  return salt;
}
