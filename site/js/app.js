// Kinthread app shell: router, sidebar, search, hub, tool pages, methods.
import { engine, EngineError } from './engine.js';
import { TOOLS, CATEGORIES, WORKFLOWS, byId } from './tools/index.js';
import { coerce, encodeState, decodeState, parseHash } from './schema.js';
import { InputError } from './tools/common.js';
import { h, kit, exportCSV, exportJSON, exportPNG, toast, setChromosomeLengths } from './ui.js';

const main = document.getElementById('main');
const nav = document.getElementById('nav-tools');
const search = document.getElementById('search');
let disposeHero = null;

// ---------- sidebar ----------
function buildNav() {
  nav.replaceChildren(...CATEGORIES.map((c) =>
    h('div', { class: 'nav-group' },
      h('p', { class: 'nav-cat', text: c.name }),
      h('ul', {}, TOOLS.filter((t) => t.category === c.id).map((t) =>
        h('li', {}, h('a', { href: `#/t/${t.id}`, 'data-tool': t.id, text: t.name })))))));
}

function markNav(id) {
  for (const a of nav.querySelectorAll('a')) a.classList.toggle('active', a.dataset.tool === id);
  for (const a of document.querySelectorAll('.nav-pages a')) a.classList.toggle('active', a.getAttribute('href') === location.hash || (a.getAttribute('href') === '#/' && !id && (location.hash === '' || location.hash === '#/')));
}

const menuBtn = document.getElementById('menu-toggle');
menuBtn.addEventListener('click', () => {
  const open = document.body.classList.toggle('nav-open');
  menuBtn.setAttribute('aria-expanded', String(open));
});
function closeMenu() { document.body.classList.remove('nav-open'); menuBtn.setAttribute('aria-expanded', 'false'); }

// ---------- search ----------
function score(tool, q) {
  const hay = [tool.name, tool.summary, tool.technique, tool.problem, ...tool.keywords].join(' ').toLowerCase();
  let s = 0;
  for (const w of q.toLowerCase().split(/\s+/).filter(Boolean)) {
    if (tool.name.toLowerCase().includes(w)) s += 5;
    else if (tool.keywords.some((k) => k.includes(w))) s += 3;
    else if (hay.includes(w)) s += 1;
    else return 0;
  }
  return s;
}

search.addEventListener('input', () => {
  const q = search.value.trim().slice(0, 80);
  if (parseHash(location.hash).route !== 'hub') { if (q) location.hash = '#/'; }
  renderSearch(q);
});
search.addEventListener('keydown', (e) => {
  if (e.key === 'Enter') {
    const first = document.querySelector('.card-grid .tool-card');
    if (first) { location.hash = first.getAttribute('href'); search.value = ''; closeMenu(); }
  }
});

function renderSearch(q) {
  const box = document.getElementById('hub-tools');
  if (!box) return;
  if (!q) { box.replaceChildren(...categorySections()); return; }
  const hits = TOOLS.map((t) => [t, score(t, q)]).filter(([, s]) => s > 0).sort((a, b) => b[1] - a[1]).map(([t]) => t);
  box.replaceChildren(
    h('h2', { class: 'section-title', text: hits.length ? `${hits.length} tool${hits.length > 1 ? 's' : ''} for “${q}”` : `Nothing matches “${q}”` }),
    h('div', { class: 'card-grid' }, hits.map(card)));
}

function card(t) {
  const cat = CATEGORIES.find((c) => c.id === t.category);
  return h('a', { class: `tool-card cat-${t.category}`, href: `#/t/${t.id}` },
    h('span', { class: 'card-cat', text: cat.name }),
    h('span', { class: 'card-name', text: t.name }),
    h('span', { class: 'card-sum', text: t.summary }),
    h('span', { class: 'card-tech', text: t.technique }));
}

function categorySections() {
  return CATEGORIES.map((c) => h('section', { class: 'cat-section', id: `cat-${c.id}` },
    h('div', { class: 'cat-head' }, h('h2', { class: 'section-title', text: c.name }), h('p', { class: 'cat-blurb', text: c.blurb })),
    h('div', { class: 'card-grid' }, TOOLS.filter((t) => t.category === c.id).map(card))));
}

// ---------- hub ----------
async function renderHub() {
  const heroCanvas = h('div', { class: 'hero-3d', id: 'hero-3d', 'aria-label': 'Three-dimensional karyotype showing DNA shared by two relatives' });
  const relButtons = h('div', { class: 'hero-controls', role: 'group', 'aria-label': 'Choose a relationship' });
  const caption = h('p', { class: 'hero-caption', id: 'hero-caption', text: 'Loading the engine…' });
  main.replaceChildren(
    h('section', { class: 'hero' },
      h('div', { class: 'hero-text' },
        h('p', { class: 'eyebrow', text: 'An open genetics lab' }),
        h('h1', {}, 'Kinthread'),
        h('p', { class: 'lede', text: 'Fifteen heredity tools that do the exact maths genetics counsellors, students and genealogists usually do by hand: pedigree risks, DNA-match relationships, paternity, population tests and gene maps.' }),
        h('ul', { class: 'hero-facts' },
          h('li', {}, h('strong', { text: '15' }), ' tools'),
          h('li', {}, h('strong', { text: '4' }), ' fields'),
          h('li', {}, h('strong', { text: '1' }), ' C++ core in WebAssembly'),
          h('li', {}, h('strong', { text: '0' }), ' data leaves your browser')),
        h('div', { class: 'hero-actions' },
          h('a', { class: 'btn primary', href: '#/t/carrier', text: 'Try pedigree risk' }),
          h('a', { class: 'btn', href: '#/t/sharedcm', text: 'Decode a DNA match' }))),
      h('figure', { class: 'hero-figure' }, heroCanvas, h('figcaption', {}, caption, relButtons))),
    h('div', { id: 'hub-tools' }),
    h('section', { class: 'workflows-strip' },
      h('h2', { class: 'section-title', text: 'Workflows: tools that feed each other' }),
      h('div', { class: 'flow-grid' }, WORKFLOWS.map(flowCard))),
  );
  renderSearch(search.value.trim());
  try {
    const eng = await engine();
    const { mountKaryotype } = await import('./karyotype3d.js');
    const lengths = Array.from(eng.call('chromosomes', [], 22));
    setChromosomeLengths(lengths);
    if (!document.body.contains(heroCanvas)) return;
    const view = mountKaryotype(heroCanvas, lengths);
    disposeHero = view.dispose;
    const rels = [['Parent', 0], ['Sibling', 1], ['Grandparent', 3], ['First cousin', 5], ['Second cousin', 10]];
    let seed = 1;
    const show = (rel, name) => {
      const o = eng.call('sharedcm', [-1, -1, 7, 50, seed++, rel], 4096);
      const nrel = o[0], nb = o[1], base = 3 + 8 * nrel + nb * nrel, ns = o[base];
      const segs = [];
      for (let i = 0; i < ns; i++) { const b = base + 2 + 4 * i; segs.push({ chrom: o[b], start: o[b + 1], end: o[b + 2], full: o[b + 3] === 1 }); }
      view.setSegments(segs);
      const total = segs.reduce((a, x) => a + x.end - x.start, 0);
      caption.textContent = `A simulated ${name.toLowerCase()} pair shares ${Math.round(total).toLocaleString('en-AU')} cM in ${segs.length} segments. Every click is a new meiosis.`;
      for (const b of relButtons.children) b.setAttribute('aria-pressed', String(b.dataset.rel === String(rel)));
    };
    relButtons.replaceChildren(...rels.map(([name, rel]) => h('button', { type: 'button', class: 'chip', dataset: { rel: String(rel) }, 'aria-pressed': 'false', onclick: () => show(rel, name), text: name })));
    show(5, 'First cousin');
  } catch (e) {
    caption.textContent = '3D view unavailable in this browser; every tool still works.';
  }
}

function flowCard(w) {
  return h('div', { class: 'flow-card' },
    h('h3', { text: w.name }),
    h('ol', { class: 'flow-steps' }, w.steps.map((id) => h('li', {}, h('a', { href: `#/t/${id}`, text: byId.get(id).name })))),
    h('p', { text: w.text }));
}

// ---------- tool page ----------
function fieldInput(f, value, error) {
  const id = `f-${f.key}`;
  let input;
  if (f.type === 'select') {
    input = h('select', { id, name: f.key }, f.options.map((o) => h('option', { value: o.value, text: o.label, selected: o.value === value })));
  } else if (f.type === 'textarea') {
    input = h('textarea', { id, name: f.key, rows: f.rows || 5, maxlength: f.maxLength, spellcheck: 'false', autocapitalize: 'off' });
    input.value = value;
  } else {
    const isNum = f.type === 'number' || f.type === 'int';
    input = h('input', { id, name: f.key, type: isNum ? 'number' : 'text', inputmode: isNum ? 'decimal' : null, min: isNum ? f.min : null, max: isNum ? f.max : null, step: isNum ? (f.step ?? 'any') : null, maxlength: isNum ? null : f.maxLength, autocomplete: 'off', spellcheck: 'false' });
    input.value = String(value);
  }
  if (error) input.setAttribute('aria-invalid', 'true');
  return h('div', { class: `field field-${f.type}` },
    h('label', { for: id, text: f.label }),
    input,
    f.help ? h('p', { class: 'help', text: f.help }) : null,
    error ? h('p', { class: 'field-error', text: error }) : null);
}

function readForm(form, tool) {
  const raw = {};
  for (const f of tool.fields) raw[f.key] = form.elements[f.key].value;
  return raw;
}

async function renderTool(id, state) {
  const tool = byId.get(id);
  if (!tool) { location.hash = '#/'; return; }
  const cat = CATEGORIES.find((c) => c.id === tool.category);
  const decoded = state ? decodeState(state) : null;
  const initial = decoded ?? tool.presets[0].values;
  let { values, errors } = coerce(tool.fields, { ...Object.fromEntries(tool.fields.map((f) => [f.key, f.default])), ...initial });
  if (state && !decoded) toast('That shared link was damaged, so the example was loaded instead.');
  else if (decoded && Object.keys(errors).length) toast(`Some values in the link were out of range and were reset: ${Object.keys(errors).join(', ')}.`);

  const form = h('form', { class: 'tool-form', novalidate: true, 'aria-label': `${tool.name} inputs` });
  const presetSel = h('select', { id: 'preset', 'aria-label': 'Examples' },
    h('option', { value: '', text: 'Load an example…' }),
    tool.presets.map((p, i) => h('option', { value: String(i), text: p.label })));
  const results = h('div', { class: 'results', 'aria-live': 'polite' });
  const stepsBox = h('ol', { class: 'steps' });
  const chainBox = h('div', { class: 'chains' });
  let last = null;

  const fieldsBox = h('div', { class: 'fields' });
  const drawFields = () => fieldsBox.replaceChildren(...tool.fields.map((f) => fieldInput(f, values[f.key], errors[f.key])));
  drawFields();
  form.append(
    h('div', { class: 'preset-row' }, h('label', { for: 'preset', class: 'sr-only', text: 'Examples' }), presetSel),
    fieldsBox,
    h('div', { class: 'form-actions' }, h('button', { type: 'submit', class: 'btn primary', text: 'Calculate' })));

  const run = async () => {
    const res = coerce(tool.fields, readForm(form, tool));
    values = res.values; errors = res.errors;
    if (Object.keys(errors).length) { drawFields(); results.replaceChildren(h('p', { class: 'error-box', text: 'Fix the highlighted fields.' })); return; }
    drawFields();
    history.replaceState(null, '', `#/t/${tool.id}?s=${encodeState(values)}`);
    results.replaceChildren(h('p', { class: 'busy', text: 'Calculating…' }));
    await new Promise((r) => setTimeout(r, 0));
    try {
      const eng = await engine();
      if (!kit.karyotype([], '') && tool.id === 'sharedcm') setChromosomeLengths(Array.from(eng.call('chromosomes', [], 22)));
      const t0 = performance.now();
      last = tool.compute(values, eng);
      const ms = performance.now() - t0;
      const nodes = tool.view(last, values, kit);
      results.replaceChildren(...nodes, h('p', { class: 'timing', text: `Computed in ${ms < 1 ? '<1' : Math.round(ms)} ms in your browser.` }));
      if (tool.id === 'sharedcm' && last.example.length) mount3dPanel(results, last.example, eng);
      stepsBox.replaceChildren(...tool.steps(last, values).map((s) => h('li', { text: s })));
      chainBox.replaceChildren(...(tool.chains || []).filter((c) => !c.when || c.when(last)).map((c) => {
        const target = byId.get(c.to);
        const next = { ...Object.fromEntries(target.fields.map((f) => [f.key, f.default])), ...target.presets[0].values, ...c.values(last, values) };
        return h('a', { class: 'btn chain', href: `#/t/${c.to}?s=${encodeState(coerce(target.fields, next).values)}` }, h('span', { text: c.label }), h('span', { class: 'arrow', 'aria-hidden': 'true', text: ' →' }));
      }));
    } catch (e) {
      last = null;
      const msg = e instanceof InputError || e instanceof EngineError ? e.message : 'Something went wrong while computing.';
      results.replaceChildren(h('div', { class: 'error-box', role: 'alert' }, msg.split('\n').map((m) => h('p', { text: m }))));
      stepsBox.replaceChildren();
      chainBox.replaceChildren();
      if (!(e instanceof InputError || e instanceof EngineError)) console.warn(e);
    }
  };

  form.addEventListener('submit', (e) => { e.preventDefault(); run(); });
  presetSel.addEventListener('change', () => {
    const p = tool.presets[Number(presetSel.value)];
    if (!p) return;
    ({ values, errors } = coerce(tool.fields, { ...Object.fromEntries(tool.fields.map((f) => [f.key, f.default])), ...p.values }));
    drawFields();
    presetSel.value = '';
    run();
  });

  const actions = h('div', { class: 'actions', role: 'toolbar', 'aria-label': 'Share and export' },
    h('button', { type: 'button', class: 'btn small', text: 'Copy link', onclick: async () => {
      try { await navigator.clipboard.writeText(location.href); toast('Link copied: it reopens this tool with these inputs.'); }
      catch { toast('Copy the address bar to share these inputs.'); }
    } }),
    h('button', { type: 'button', class: 'btn small', text: 'CSV', onclick: () => last && exportCSV(`kinthread-${tool.id}`, tool.exportRows(last)) }),
    h('button', { type: 'button', class: 'btn small', text: 'JSON', onclick: () => last && exportJSON(`kinthread-${tool.id}`, { tool: tool.id, inputs: values, result: last }) }),
    h('button', { type: 'button', class: 'btn small', text: 'PNG', onclick: () => {
      const svg = results.querySelector('[data-export] svg');
      if (svg) exportPNG(`kinthread-${tool.id}`, svg).catch(() => toast('PNG export is not available in this browser.'));
    } }));

  main.replaceChildren(h('article', { class: `tool cat-${tool.category}` },
    h('nav', { class: 'crumbs', 'aria-label': 'Breadcrumb' }, h('a', { href: '#/', text: 'All tools' }), h('span', { 'aria-hidden': 'true', text: ' / ' }), h('a', { href: `#/`, onclick: () => setTimeout(() => document.getElementById(`cat-${cat.id}`)?.scrollIntoView(), 50), text: cat.name })),
    h('header', { class: 'tool-head' },
      h('h1', { text: tool.name }),
      h('p', { class: 'lede', text: tool.summary }),
      h('p', { class: 'tech-tag' }, h('span', { class: 'tag-label', text: 'Technique' }), h('span', { text: tool.technique }))),
    h('p', { class: 'problem' }, h('strong', { text: 'The problem. ' }), tool.problem),
    h('div', { class: 'workbench' },
      h('section', { class: 'panel inputs', 'aria-label': 'Inputs' }, h('h2', { class: 'panel-title', text: 'Inputs' }), form),
      h('section', { class: 'panel outputs', 'aria-label': 'Results' }, h('div', { class: 'panel-head' }, h('h2', { class: 'panel-title', text: 'Result' }), actions), results, chainBox)),
    h('div', { class: 'explain' },
      h('section', { class: 'panel' }, h('h2', { class: 'panel-title', text: 'Worked steps' }), stepsBox),
      h('section', { class: 'panel' },
        h('h2', { class: 'panel-title', text: 'Method' }),
        h('div', { class: 'formula' }, tool.method.map((m) => h('code', { text: m }))),
        h('h3', { text: 'Limits' }), h('ul', { class: 'limits' }, tool.limits.map((l) => h('li', { text: l }))),
        h('h3', { text: 'References' }), h('ul', { class: 'refs' }, tool.refs.map((r) => h('li', { text: r })))))));
  document.title = `${tool.name} · Kinthread`;
  run();
}

async function mount3dPanel(results, segments, eng) {
  try {
    const { mountKaryotype } = await import('./karyotype3d.js');
    const box = h('div', { class: 'panel-3d', 'aria-label': '3D view of the shared segments' });
    const fig = h('figure', { class: 'chart-fig' }, h('figcaption', {}, h('span', { class: 'chart-title', text: 'The same segments in 3D (drag to turn)' })), box);
    const timing = results.querySelector('.timing');
    results.insertBefore(fig, timing);
    const view = mountKaryotype(box, Array.from(eng.call('chromosomes', [], 22)), { interactive: true });
    view.setSegments(segments);
    const prev = disposeHero; disposeHero = () => { view.dispose(); if (prev) prev(); };
  } catch { /* 3D is optional */ }
}

// ---------- methods & workflows ----------
function renderMethods() {
  main.replaceChildren(h('article', { class: 'doc' },
    h('h1', { text: 'Methods' }),
    h('p', { class: 'lede', text: 'Every tool runs on one C++ core compiled to WebAssembly with no imports at all: the maths library, random numbers and memory arena are part of the engine. Each tool is tested against a closed-form answer or an independent brute-force method.' }),
    ...CATEGORIES.map((c) => h('section', { class: 'method-cat' },
      h('h2', { text: c.name }),
      ...TOOLS.filter((t) => t.category === c.id).map((t) => h('div', { class: 'method-item' },
        h('h3', {}, h('a', { href: `#/t/${t.id}`, text: t.name })),
        h('p', { class: 'tech-line', text: t.technique }),
        h('div', { class: 'formula' }, t.method.map((m) => h('code', { text: m }))),
        h('ul', { class: 'refs' }, t.refs.map((r) => h('li', { text: r })))))))));
  document.title = 'Methods · Kinthread';
}

function renderWorkflows() {
  main.replaceChildren(h('article', { class: 'doc' },
    h('h1', { text: 'Workflows' }),
    h('p', { class: 'lede', text: 'Some answers need more than one tool. These chains pass a result straight into the next tool through its link, so each step stays checkable on its own.' }),
    h('div', { class: 'flow-grid' }, WORKFLOWS.map(flowCard))));
  document.title = 'Workflows · Kinthread';
}

function renderAbout() {
  main.replaceChildren(h('article', { class: 'doc' },
    h('h1', { text: 'About Kinthread' }),
    h('p', { class: 'lede', text: 'Kinthread is an educational genetics lab. It explains its working at every step so you can check it, learn from it and see where a model stops being realistic.' }),
    h('h2', { text: 'Privacy' }),
    h('p', { text: 'Nothing you type leaves your browser. There are no trackers, no cookies, no external fonts or scripts, and the page refuses network requests to anywhere but itself (Content Security Policy).' }),
    h('h2', { text: 'Not medical or legal advice' }),
    h('p', { text: 'The risk and identity tools reproduce textbook methods for learning and checking. Real decisions about health, parentage or forensics need accredited professionals, validated population databases and laboratory quality control.' }),
    h('h2', { text: 'Source' }),
    h('p', {}, 'Open source under the MIT licence: ', h('a', { href: 'https://github.com/reihooneh/kinthread', rel: 'noopener', text: 'github.com/reihooneh/kinthread' }), '.')));
  document.title = 'About · Kinthread';
}

// ---------- router ----------
function route() {
  if (disposeHero) { disposeHero(); disposeHero = null; }
  closeMenu();
  const r = parseHash(location.hash);
  markNav(r.route === 'tool' ? r.id : null);
  if (r.route === 'tool') renderTool(r.id, r.state);
  else if (r.route === 'methods') renderMethods();
  else if (r.route === 'workflows') renderWorkflows();
  else if (r.route === 'about') renderAbout();
  else { document.title = 'Kinthread · an open genetics lab'; renderHub(); }
  window.scrollTo(0, 0);
}

let lastHashPath = null;
window.addEventListener('hashchange', () => {
  // ignore our own replaceState updates of the query part
  const path = location.hash.split('?')[0];
  if (path === lastHashPath && parseHash(location.hash).route === 'tool' && document.querySelector('.tool')) { return; }
  lastHashPath = path;
  route();
});
buildNav();
lastHashPath = location.hash.split('?')[0];
route();
