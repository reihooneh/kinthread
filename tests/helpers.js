import { readFileSync } from 'node:fs';
import { Engine } from '../site/js/engine.js';
import { coerce } from '../site/js/schema.js';

let eng;
export async function engine() {
  if (!eng) eng = await Engine.fromBytes(readFileSync(new URL('../site/kinthread.wasm', import.meta.url)));
  return eng;
}
/** Validate values through the tool schema exactly as the page does, then run. */
export async function run(tool, values) {
  const { values: v, errors } = coerce(tool.fields, values);
  if (Object.keys(errors).length) throw new Error(`schema rejected: ${JSON.stringify(errors)}`);
  return tool.compute(v, await engine());
}
export const close = (a, b, tol) => Math.abs(a - b) <= tol;
