// Kinthread engine bridge: loads the C++ core (WebAssembly, no imports) and
// exposes one uniform call. Every tool takes a flat list of numbers and returns
// a flat Float64Array; the tool modules pack and unpack those arrays.

const ERRORS = {
  [-1]: 'Some input is outside the range this tool accepts.',
  [-2]: 'The result was larger than expected (output buffer too small).',
  [-3]: 'This input is too large to compute in the browser.',
  [-4]: 'This pedigree has too many interlocking loops for exact computation. Remove some people or marriages between relatives.',
  [-5]: 'These observations are impossible under the chosen model. Check the statuses, test results or genotypes.',
};

export class EngineError extends Error {
  constructor(code, fn) {
    super(ERRORS[code] || `Engine error ${code}`);
    this.code = code;
    this.fn = fn;
  }
}

export class Engine {
  constructor(instance) {
    this.x = instance.exports;
  }

  static async fromBytes(bytes) {
    const { instance } = await WebAssembly.instantiate(bytes, {});
    return new Engine(instance);
  }

  static async load(url = new URL('../kinthread.wasm', import.meta.url)) {
    const res = await fetch(url);
    if (!res.ok) throw new Error(`Could not load the engine (${res.status})`);
    return Engine.fromBytes(await res.arrayBuffer());
  }

  /**
   * Run core function `name` with numeric inputs; `cap` bounds the output size.
   * Throws EngineError for negative status codes.
   */
  call(name, inputs, cap = 4096) {
    const fn = this.x[`kt_${name}`];
    if (typeof fn !== 'function') throw new Error(`Unknown engine function ${name}`);
    if (!Array.isArray(inputs) && !(inputs instanceof Float64Array)) throw new TypeError('inputs must be an array');
    if (inputs.length > 200000) throw new EngineError(-3, name);
    for (const v of inputs) if (typeof v !== 'number' || Number.isNaN(v)) throw new EngineError(-1, name);
    this.x.kt_reset();
    const inPtr = this.x.kt_alloc(Math.max(1, inputs.length));
    const outPtr = this.x.kt_alloc(cap);
    if (!inPtr || !outPtr) throw new EngineError(-3, name);
    new Float64Array(this.x.memory.buffer, inPtr, inputs.length).set(inputs);
    const n = fn(inPtr, inputs.length, outPtr, cap);
    if (n < 0) throw new EngineError(n, name);
    // copy out before the next call reuses the arena
    return new Float64Array(this.x.memory.buffer, outPtr, n).slice();
  }
}

let shared = null;
/** One engine per page, loaded on first use. */
export function engine() {
  if (!shared) shared = Engine.load();
  return shared;
}
