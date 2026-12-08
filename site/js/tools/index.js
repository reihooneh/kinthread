// The tool registry: categories, tools and the workflows that chain them.
import { carrier, kinship, liability, mito } from './family.js';
import { hwe, abo, ld, drift, coalescent } from './population.js';
import { cross, threepoint, lod } from './linkage.js';
import { sharedcm, paternity, rmp } from './identity.js';

export const CATEGORIES = [
  { id: 'family', name: 'Family risk', blurb: 'Pedigrees, relatedness and recurrence: the questions a genetics clinic hears every day.' },
  { id: 'identity', name: 'DNA identity', blurb: 'What shared DNA and STR profiles really say about who is related to whom.' },
  { id: 'population', name: 'Populations', blurb: 'Allele frequencies, equilibrium, drift and the genealogies behind diversity.' },
  { id: 'linkage', name: 'Crosses & mapping', blurb: 'From Mendel’s peas to linkage maps and LOD scores.' },
];

export const TOOLS = [carrier, kinship, liability, mito, sharedcm, paternity, rmp, hwe, abo, ld, drift, coalescent, cross, threepoint, lod];

export const byId = new Map(TOOLS.map((t) => [t.id, t]));

export const WORKFLOWS = [
  { name: 'From a population survey to a family\'s risk', steps: ['hwe', 'carrier'], text: 'Test genotype counts for Hardy–Weinberg, then carry the allele frequency into a pedigree as the founders\' prior.' },
  { name: 'From a DNA match to a recurrence risk', steps: ['sharedcm', 'liability'], text: 'Turn shared centimorgans into the most likely relationship, then use its kinship to estimate the risk of a common condition.' },
  { name: 'From a family tree to a recurrence risk', steps: ['kinship', 'liability'], text: 'Compute the exact kinship of any two people, including double and inbred relationships, then feed it to the liability model.' },
  { name: 'From a testcross to a predicted cross', steps: ['threepoint', 'cross'], text: 'Map three genes from testcross progeny, then predict every class of a new cross using those map distances.' },
];
