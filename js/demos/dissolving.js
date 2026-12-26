import { registerDemo } from './registry.js';

export const dissolvingDemo = {
  id: 'dissolving',
  title: 'Dissolving ionic compounds',
  /** id: entry of SALTS in data/salts.js; `soluble` picks the texts shown while it runs. */
  compounds: [
    {
      id: 'NaCl', formula: 'NaCl', name: 'sodium chloride, table salt', soluble: true,
      description: 'Na⁺ and Cl⁻ ions alternate in a cubic crystal, held together by the attraction of opposite ' +
        'charges. Water pulls at the ions on the surface: O atoms (δ−) turn to Na⁺, H atoms (δ+) to Cl⁻. ' +
        'Corner ions have the fewest neighbours and usually leave first.',
    },
    {
      id: 'KCl', formula: 'KCl', name: 'potassium chloride', soluble: true,
      description: 'The same crystal structure as table salt, but K⁺ is larger than Na⁺. It sits further from its ' +
        'neighbours, so it is held less tightly, both by Cl⁻ and by water. Its water shell is larger and looser.',
    },
    {
      id: 'CaCl2', formula: 'CaCl₂', name: 'calcium chloride', soluble: true,
      description: 'Every Ca²⁺ comes with two Cl⁻. The double charge of Ca²⁺ attracts Cl⁻ strongly, but it attracts ' +
        'water strongly as well: each dissolved Ca²⁺ holds a firm shell of about 7 or 8 water molecules. Real calcium ' +
        'chloride gives off heat when it dissolves.',
    },
    {
      id: 'AgCl', formula: 'AgCl', name: 'silver chloride, almost insoluble', soluble: false,
      description: 'Built like table salt, but Ag⁺ and Cl⁻ share electrons to some degree, which holds them together ' +
        'more strongly than water can pull. Only about 2 mg dissolve in a litre of water: compare it with NaCl.',
    },
  ],
  note: 'Time is shortened: real crystals dissolve in nanoseconds or much longer. Here the attraction between the ions of ' +
    'the soluble salts is somewhat weakened, so that you can watch it happen. For AgCl it is strengthened, to stand ' +
    'in for its partly covalent bonds.',
  halfExtents: [11.5, 9, 9],
  startTemperature: 300,
  startSpeed: 1, // ps per second
  workPlane: false,
};

registerDemo(dissolvingDemo);
