# Security

Kinthread is a static site. All computation happens in the visitor's browser; there is no server, account, cookie, analytics or third-party request.

## Threat model

| Threat | Where it could enter | Mitigation |
|---|---|---|
| Script injection (XSS) | Pedigree names, locus names, any text field, values in a shared link | Text is inserted only with `textContent` / SVG text nodes, never `innerHTML`; strict CSP (`default-src 'none'; script-src 'self' 'wasm-unsafe-eval'`, no inline code); tests inject `<script>` and `onerror` payloads |
| Malicious shared link | `#/t/<tool>?s=<base64url>` | Tool id must match `[a-z0-9-]{1,24}` and exist; state ≤ 24 kB, strict UTF-8, must be a flat object of strings/numbers (`__proto__`, nested objects dropped); every field re-validated by the same schema as the form; out-of-range values reset with a notice |
| Denial of service (huge or pathological input) | Replicate counts, population sizes, pedigrees, loci lists | Every field has min/max/length bounds; parsers cap lines, people (64), loci (40), alleles (80); work budgets (replicates × generations ≤ 6 M, samples × genealogies ≤ 4 M); exact pedigree elimination refuses factor tables over 3¹² entries; fixed 24 MiB arena. Largest valid input per tool measured at ≈ 1.3 s or less |
| Memory corruption in the engine | Any numbers passed to WebAssembly | Engine re-validates counts, ranges and integer-ness of every input and checks lengths before every read; output capacity enforced; native tests and random-input fuzzing under AddressSanitizer + UBSan |
| NaN / Infinity propagation | Number fields, decoded state | Schema rejects non-finite values; the bridge refuses NaN before calling the engine |
| CSV formula injection | Exported CSV opened in a spreadsheet | Text cells starting with `= + - @` are prefixed with `'` |
| Data exfiltration / tracking | Network | CSP `connect-src 'self'`, self-hosted fonts and three.js, `referrer` disabled; Playwright tests fail on any external request |
| Misuse of results | Health, parentage and forensic tools | Clear limits on every tool; illustrative allele frequencies are labelled; "educational, not advice" on every page |

## Reporting a vulnerability

Please email **reihaneh26686@gmail.com** with the subject "Kinthread security", a description and steps to reproduce. I aim to reply within a week. Please do not open a public issue for an unfixed vulnerability.
