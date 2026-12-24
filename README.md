# Clinical Variant Triage & VUS Explorer

**GenomeX 2026 · Variant Interpretation Lab**

> Predicted molecular consequence ≠ confirmed clinical pathogenicity

A small, dependency-light web application for sorting public or synthetic genetic variants into
pathogenic / likely pathogenic, uncertain (VUS or conflicting), benign / likely benign, and other
categories. It resolves input through the keyless Ensembl REST API, adds NCBI ClinVar annotations,
shows every VEP transcript consequence, and generates evidence-gap cards for uncertain variants.

This is an educational and research tool. It is **not** a medical device, does **not** perform
ACMG/AMP classification, and does **not** provide clinical advice.

## Features

- Accepts up to 200 lines of rsIDs, HGVS, SPDI, or VCF-style variants per run.
- Switches between GRCh38 (`rest.ensembl.org`) and GRCh37 (`grch37.rest.ensembl.org`) without mixing
  or converting coordinates.
- Resolves variants with Ensembl Variant Recoder and batch VEP, then restates ClinVar germline
  classifications with their review status.
- Shows every transcript consequence in a drawer, with canonical, MANE Select, biotype, impact,
  HGVSc/HGVSp, SIFT and PolyPhen-2 fields when available.
- Groups results into summary counts with filter pills and a gene/rsID search.
- Generates per-VUS evidence-gap cards covering population frequency, conservation, segregation,
  functional assays, in-silico predictors, ClinVar review status and ACMG/AMP classification.
- Exports CSV, JSON and Markdown with the assembly, Ensembl host, timestamp and disclaimer embedded.
- Handles Ensembl/NCBI 429 responses with `Retry-After`-aware exponential backoff, percent-encodes
  HGVS characters such as `>` in URL paths, and flags empty transcript sets as possible assembly
  mismatches.

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 app.py
```

Open <http://localhost:12000>. The port can be changed with `PORT=8080 python3 app.py`.

Optional environment variables:

| Variable | Purpose |
| --- | --- |
| `PORT` | HTTP port (default `12000`) |
| `NCBI_API_KEY` | Raises the NCBI E-utilities limit from 3 to 10 requests/second |
| `CVT_LIVE_TESTS` | Set to `1` to run the live Ensembl/ClinVar integration tests |

No API key is required for Ensembl. The app sends only the submitted variant strings to Ensembl and
NCBI; it stores no input and has no database.

## Input formats

One variant per line. Blank lines and lines beginning with `#` are ignored.

```text
rs113993960
NM_000492.3:c.1521_1523del
NC_000017.11:7675087:C:T
7 117559591 rs113993960 TCTT T
```

- **rsID** — resolved independently on the selected assembly.
- **HGVS** — coding, transcript, or genomic notation.
- **SPDI** — `accession:position:deleted:inserted` (0-based, as in the SPDI specification).
- **VCF-style** — `CHROM POS [ID] REF ALT`; symbolic and multi-allelic ALT columns are rejected with
  an explanation.

Genomic HGVS and SPDI inputs that name a RefSeq chromosome accession are checked against the selected
assembly before any request. A GRCh38 accession with GRCh37 selected is rejected rather than silently
reinterpreted.

## How the badge is chosen

ClinVar records are retrieved from NCBI E-utilities. The badge follows the record with the strongest
review status:

`practice guideline` > `reviewed by expert panel` > `multiple submitters, no conflicts` >
`single submitter` > `conflicting` > `no assertion criteria provided` > `no assertion provided`.

If ClinVar is unavailable, the badge falls back to Ensembl's ClinVar-derived significance strings and
is marked as having no review status. `Conflicting` and non-pathogenicity categories such as
`drug response` are shown explicitly instead of being forced into a VUS or benign bucket. A variant
with no ClinVar record is labelled `NO CLINVAR`, not `BENIGN`.

## Project layout

```text
app.py                 Flask entry point, API routes, security headers
cvt/config.py          App metadata, assemblies, disclaimers, presets
cvt/parser.py          rsID / HGVS / SPDI / VCF parsing and validation
cvt/ensembl.py         Variant Recoder, batch VEP, Variation clients
cvt/clinvar.py         NCBI dbSNP + ClinVar E-utilities client
cvt/classify.py        ClinVar normalisation, badge selection, frequency, evidence gaps
cvt/triage.py          Orchestration, transcript building, flags, summaries
cvt/net.py             Per-host rate limiting, 429/5xx backoff, friendly errors
cvt/cache.py           Small bounded TTL cache
static/index.html      UI shell and About modal
static/styles.css      Clinical theme, responsive layout, drawer
static/app.js          UI state, rendering, filters, transcript drawer
static/export.js       Pure CSV / JSON / Markdown export builders
tests/                 Python unit/API tests and Node export tests
```

## API

### `GET /api/health`

Returns service status and version metadata.

### `GET /api/meta`

Returns assemblies, presets, limits, data-source descriptions, the privacy note, the disclaimer and
the About/methodology sections used by the modal.

### `POST /api/triage`

```json
{
  "assembly": "GRCh38",
  "input": "rs113993960\nNM_000492.3:c.1521_1523del"
}
```

Returns `meta`, `summary`, `variants`, `errors` and `warnings`. Each variant carries its input, rsID,
gene, VEP consequence, coordinates, alleles, ClinVar classification and review status, frequency
annotations, all transcript consequences, canonical transcript details, flags, and (for VUS or
conflicting variants) an `evidence_gaps` object.

## Tests

```bash
python3 -m unittest discover -s tests -v
node --test tests/test_export.js
```

The default Python suite uses no network. The two live integration tests are skipped unless
`CVT_LIVE_TESTS=1` is set.

## Methodology and limitations

- VEP consequence terms describe a predicted effect on a transcript, not a clinical outcome.
- Allele rarity describes how often a variant is observed, not whether it damages a gene. Most rare
  variants are benign, and frequency depends on ancestry and ascertainment.
- A defensible interpretation needs population frequency in the right ancestry group, conservation
  and constraint, family segregation, functional assays, in-silico concordance, and a reviewed
  ClinVar record, assembled under ACMG/AMP rules by qualified curators.
- Ensembl and ClinVar may be unavailable or rate-limited. ClinVar records can be outdated or describe
  a different allele of the same rsID. Transcript sets, canonical choices and MANE Select change
  between releases. In-memory caches can serve data up to a few hours old.
- Always verify against current ClinVar, gnomAD and the primary literature, and involve a certified
  clinical genetics professional before any clinical use.

## Privacy

Paste synthetic or public variants only. Never enter identifiable patient data — names, medical record
numbers, dates of birth, pedigrees, or any protected health information. Submitted variant strings are
sent to Ensembl and NCBI for annotation; the application does not store them.
