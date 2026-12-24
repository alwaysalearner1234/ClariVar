"use strict";

const test = require("node:test");
const assert = require("node:assert/strict");

const {
  buildCsv,
  buildJson,
  buildMarkdown,
  csvCell,
  fileStamp,
} = require("../static/export.js");

const fixture = {
  meta: {
    assembly: "GRCh38",
    assembly_description: "Current human reference (hg38)",
    ensembl_host: "https://rest.ensembl.org",
    clinvar_source: "NCBI ClinVar via E-utilities (esearch + esummary)",
    generated_at: "2026-12-23T21:00:00Z",
    generated_at_display: "2026-12-23 21:00 UTC",
    app_version: "1.0.0",
    methodology_version: "2026.1",
    request_id: "abc123def456",
    disclaimer: "EDUCATIONAL AND RESEARCH USE ONLY. Not a medical device.",
  },
  summary: {
    total: 2,
    pathogenic: 1,
    vus: 1,
    benign: 0,
    other: 0,
    unknown: 0,
    failed: 1,
  },
  variants: [
    {
      input: "rs113993960",
      input_kind: "rsid",
      rsid: "rs113993960",
      primary_gene: "CFTR",
      clinvar: {
        badge: "PATHOGENIC",
        bucket: "pathogenic",
        category: "pathogenic",
        significance_summary: "Pathogenic",
        review_label: "Practice guideline",
        accessions: ["VCV000007105"],
        conditions: ["Cystic fibrosis"],
      },
      most_severe_consequence: "inframe_insertion",
      consequence_terms: ["inframe_insertion"],
      impact: "MODERATE",
      chrom: "7",
      pos: 117559591,
      ref: "TCTT",
      alt: "T",
      alts: ["T"],
      allele_string: "TCTT/T",
      assembly: "GRCh38",
      canonical_transcript: "ENST00000003084",
      canonical_biotype: "protein_coding",
      transcripts: [{ mane_select: "NM_000492.4" }],
      transcript_count: 56,
      frequency: {
        primary: 0.007884,
        gnomad_genome: 0.007884,
        gnomad_exome: null,
        rarity: "rare",
      },
      flags: [{ message: "A note, with a comma" }],
      evidence_gaps: null,
    },
    {
      input: "rs397508023",
      input_kind: "rsid",
      rsid: "rs397508023",
      primary_gene: "BRCA2",
      clinvar: {
        badge: "VUS",
        bucket: "vus",
        category: "vus",
        is_vus: true,
        significance_summary: "Uncertain significance",
        review_label: "Multiple submitters, no conflicts",
        accessions: ["VCV0001217248"],
        conditions: [],
      },
      most_severe_consequence: "splice_donor_5th_base_variant",
      consequence_terms: ["splice_donor_5th_base_variant"],
      impact: "LOW",
      chrom: "13",
      pos: 32379320,
      ref: "G",
      alt: "A",
      alts: ["A", "C", "T"],
      allele_string: "G/A/C/T",
      assembly: "GRCh38",
      canonical_transcript: "ENST00000380152",
      canonical_biotype: "protein_coding",
      transcripts: [{ mane_select: "NM_000059.4" }],
      transcript_count: 45,
      frequency: { primary: null, gnomad_genome: null, gnomad_exome: null, rarity: "unknown" },
      flags: [],
      evidence_gaps: {
        missing_count: 6,
        total: 7,
        headline: "6 of 7 evidence types are missing or not assessed.",
        items: [
          {
            key: "population_frequency",
            label: "Population frequency",
            status: "missing",
            detail: "No gnomAD allele frequency was returned.",
          },
          {
            key: "segregation",
            label: "Family segregation",
            status: "not_assessed",
            detail: "No pedigree or phenotype data.",
          },
        ],
      },
    },
  ],
  errors: [
    { input: "not-a-variant", kind: "unknown", message: "Unrecognised input, with a comma." },
  ],
  warnings: ["1 input line(s) could not be parsed and were not sent to Ensembl."],
};

test("CSV includes provenance on every variant row", () => {
  const csv = buildCsv(fixture);
  const lines = csv.split("\r\n");
  assert.equal(lines.length, 4); // header + 2 variants + 1 error
  assert.match(lines[0], /disclaimer/);
  assert.match(lines[1], /GRCh38/);
  assert.match(lines[1], /https:\/\/rest\.ensembl\.org/);
  assert.match(lines[1], /2026-12-23T21:00:00Z/);
  assert.match(lines[1], /EDUCATIONAL AND RESEARCH USE ONLY/);
  assert.match(lines[1], /CFTR/);
  assert.match(lines[1], /PATHOGENIC/);
});

test("CSV quotes commas and escapes quotes", () => {
  assert.equal(csvCell("a,b"), '"a,b"');
  assert.equal(csvCell('a"b'), '"a""b"');
  assert.equal(csvCell("plain"), "plain");
});

test("CSV neutralises spreadsheet formulas", () => {
  assert.equal(csvCell("=SUM(A1)"), "'=SUM(A1)");
  assert.equal(csvCell("+1"), "'+1");
  assert.equal(csvCell("@cmd"), "'@cmd");
});

test("CSV keeps unresolved inputs instead of dropping them", () => {
  const csv = buildCsv(fixture);
  assert.match(csv, /UNRESOLVED/);
  assert.match(csv, /not-a-variant/);
  assert.match(csv, /Unrecognised input, with a comma\./);
});

test("JSON export is valid and carries meta, variants and disclaimer", () => {
  const payload = JSON.parse(buildJson(fixture));
  assert.equal(payload.meta.assembly, "GRCh38");
  assert.ok(payload.meta.export_generated_at);
  assert.equal(payload.summary.vus, 1);
  assert.equal(payload.variants.length, 2);
  assert.equal(payload.errors.length, 1);
  assert.match(payload.disclaimer, /EDUCATIONAL/);
});

test("Markdown export includes provenance, VUS gaps and errors", () => {
  const markdown = buildMarkdown(fixture);
  assert.match(markdown, /Genome assembly:\*\* GRCh38/);
  assert.match(markdown, /Ensembl API host:\*\* https:\/\/rest\.ensembl\.org/);
  assert.match(markdown, /Generated \(UTC\):\*\* 2026-12-23 21:00 UTC/);
  assert.match(markdown, /Educational disclaimer/);
  assert.match(markdown, /## Evidence gaps for VUS/);
  assert.match(markdown, /Population frequency/);
  assert.match(markdown, /## Unresolved inputs/);
  assert.match(markdown, /not-a-variant/);
  assert.match(markdown, /## Disclaimer/);
});

test("Markdown escapes table pipes", () => {
  const copy = JSON.parse(JSON.stringify(fixture));
  copy.variants[0].primary_gene = "A|B";
  const markdown = buildMarkdown(copy);
  assert.match(markdown, /A\\\|B/);
});

test("fileStamp is filename safe", () => {
  const stamp = fileStamp(new Date("2026-12-23T21:00:00.123Z"));
  assert.match(stamp, /^2026-12-23T21-00-00-123Z$/);
  assert.ok(!stamp.includes(":"));
});
