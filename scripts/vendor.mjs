// Copies the self-hosted runtime files (three.js and fonts) into site/.
import { mkdirSync, copyFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const nm = join(root, 'node_modules');
const files = [
  ['three/build/three.module.min.js', 'vendor/three.module.min.js'],
  ['@fontsource/instrument-serif/files/instrument-serif-latin-400-normal.woff2', 'fonts/instrument-serif-400.woff2'],
  ['@fontsource/instrument-serif/files/instrument-serif-latin-400-italic.woff2', 'fonts/instrument-serif-400-italic.woff2'],
  ['@fontsource-variable/manrope/files/manrope-latin-wght-normal.woff2', 'fonts/manrope-variable.woff2'],
  ['@fontsource/space-mono/files/space-mono-latin-400-normal.woff2', 'fonts/space-mono-400.woff2'],
  ['@fontsource/space-mono/files/space-mono-latin-700-normal.woff2', 'fonts/space-mono-700.woff2'],
];
for (const [from, to] of files) {
  const dest = join(root, 'site', to);
  mkdirSync(dirname(dest), { recursive: true });
  copyFileSync(join(nm, from), dest);
}
console.log(`vendored ${files.length} files`);
