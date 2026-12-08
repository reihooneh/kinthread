// Shared bits for tool definitions.

export class InputError extends Error {
  constructor(errors) {
    const list = Array.isArray(errors) ? errors : [{ line: 0, message: String(errors) }];
    super(list.map((e) => (e.line ? `Line ${e.line}: ${e.message}` : e.message)).join('\n'));
    this.errors = list;
  }
}

/** Unwrap a parser result or throw its errors. */
export function need(res) {
  if (res.errors && res.errors.length) throw new InputError(res.errors);
  return res.value;
}

export const RELATIVES = [
  { value: 'mz', label: 'Identical twin', phi: 0.5 },
  { value: 'first', label: 'Parent, child or sibling', phi: 0.25 },
  { value: 'second', label: 'Grandparent, aunt/uncle, half sibling', phi: 0.125 },
  { value: 'third', label: 'First cousin', phi: 0.0625 },
  { value: 'custom', label: 'Custom kinship coefficient', phi: null },
];
