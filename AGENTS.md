# AGENTS.md

Repository-specific guidance for the Clinical Variant Triage & VUS Explorer (GenomeX 2026).

## Purpose and non-negotiables

- Educational/research variant triage. Never present output as a diagnosis, ACMG/AMP classification,
  or clinical advice.
- Predicted VEP consequence and allele rarity are not pathogenicity. Keep that distinction visible in
  UI copy and exports.
- Only public or synthetic variants. Never add identifiable patient data, and never weaken the privacy
  warning.
- GRCh38 and GRCh37 coordinates must never be mixed or converted. GRCh37 uses
  `grch37.rest.ensembl.org`; GRCh38 uses `rest.ensembl.org`.
- Every export must carry assembly, Ensembl host, timestamp and the educational disclaimer.

## Run and test

```bash
python3 app.py                     # serves on http://localhost:12000 (PORT overrides)
python3 -m unittest discover -s tests -v
node --test tests/test_export.js
CVT_LIVE_TESTS=1 python3 -m unittest tests.test_api.LiveIntegrationTests -v
```

- The default Python suite must stay network-free. Put live API checks behind `CVT_LIVE_TESTS=1`.
- Node tests cover the pure export builders in `static/export.js`.
- For UI QA, use `?v=N` to bust static-asset caches. `?preset=mixed` auto-runs a preset, and
  `?drawer=<variant-key>` deep-links to a transcript drawer (variant keys are `v0`, `v1`, ...).

## Layout

- `app.py` — Flask routes, `/api/meta`, `/api/triage`, security headers.
- `cvt/parser.py` — rsID/HGVS/SPDI/VCF normalisation, 200-line limit, assembly guards.
- `cvt/ensembl.py` — Variant Recoder, batch VEP, Variation; percent-encode HGVS path segments.
- `cvt/clinvar.py` — NCBI dbSNP/ClinVar E-utilities.
- `cvt/classify.py` — ClinVar normalisation, badge choice, frequency, evidence gaps.
- `cvt/triage.py` — orchestration, transcript extraction, flags, summary.
- `cvt/net.py` — per-host rate limiting and 429/5xx backoff.
- `static/` — UI, CSS, export builders. `static/export.js` is shared with Node tests.

## Pitfalls learned

- Some HGVS strings must be percent-encoded in URL paths (`>` → `%3E`, `:` → `%3A`). Keep the
  human-readable HGVS for display; encode only the API path segment (`quote_segment`).
- rsIDs can be multi-allelic. Do not collapse transcripts across alleles; show the variant allele and
  note that ClinVar may classify alleles differently.
- A direct rsID input should be returned as its own candidate rsID, not overwritten by a colocated
  variant.
- Empty transcript consequences should be flagged as possible assembly mismatch or unsupported
  position, not silently treated as benign.
- NCBI/Ensembl 429 responses must honour `Retry-After` and back off with jitter. Do not retry other
  4xx responses.
- ClinVar absence is `NO CLINVAR`, not benign. Conflicting and non-P/B categories stay explicit.
- In-memory caches are keyed by assembly; never reuse GRCh37 data for GRCh38 or vice versa.

## Style

- Light clinical theme: soft gray page, white rounded cards, blue primary actions, amber warnings.
- Keep copy explicit and plain. Use text badges (`PATHOGENIC`, `VUS`, `BENIGN`) in addition to colour.
- Preserve responsive behaviour: 1-column cards on mobile, no horizontal overflow, full-screen
  transcript drawer on small screens.
