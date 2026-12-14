/**
 * Typical experimental bond lengths (pm) and average bond enthalpies (kJ/mol).
 * Sources: CRC Handbook / standard general-chemistry tables; values are representative averages.
 */
import { getElement } from '../data/elements.js';

const TABLE = {
  'H-H|1': [74, 436],
  'C-H|1': [109, 413], 'H-N|1': [101, 391], 'H-O|1': [96, 463], 'F-H|1': [92, 567], 'Cl-H|1': [127, 431],
  'C-C|1': [154, 348], 'C-C|2': [134, 614], 'C-C|3': [120, 839],
  'N-N|1': [145, 163], 'N-N|2': [125, 418], 'N-N|3': [110, 945],
  'O-O|1': [148, 146], 'O-O|2': [121, 498],
  'F-F|1': [142, 159], 'Cl-Cl|1': [199, 243], 'Cl-F|1': [163, 253],
  'C-N|1': [147, 293], 'C-N|2': [129, 615], 'C-N|3': [116, 891],
  'C-O|1': [143, 358], 'C-O|2': [120, 745], 'C-O|3': [113, 1072],
  'C-F|1': [135, 485], 'C-Cl|1': [177, 328],
  'N-O|1': [140, 201], 'N-O|2': [121, 607],
  'F-N|1': [136, 272], 'Cl-N|1': [175, 200],
  'F-O|1': [142, 190], 'Cl-O|1': [170, 203],
};

/** Shortening of additive covalent radii for multiple bonds when no table entry exists. */
const ORDER_FACTOR = { 1: 1, 2: 0.87, 3: 0.78 };

const key = (a, b, order) => `${[a, b].sort().join('-')}|${order}`;

/** Bond length in Å. */
export function bondLength(a, b, order = 1) {
  const entry = TABLE[key(a, b, order)];
  if (entry) return entry[0] / 100;
  return ((getElement(a).covalentRadius + getElement(b).covalentRadius) / 100) * ORDER_FACTOR[order];
}

/** Bond enthalpy in kJ/mol, or null if unknown. */
export function bondEnergy(a, b, order = 1) {
  return TABLE[key(a, b, order)]?.[1] ?? null;
}
