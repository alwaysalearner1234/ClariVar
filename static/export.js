"use strict";

/* Pure export builders shared by the browser UI and Node tests. */

(function (global) {
  function fmtInt(value) {
    const number = Number(value);
    return Number.isFinite(number) ? number.toLocaleString("en-US") : String(value ?? "—");
  }

  function fmtAf(value) {
    if (value === null || value === undefined || value === "") return "not available";
    const number = Number(value);
    if (!Number.isFinite(number)) return "not available";
    if (number === 0) return "0% (absent)";
    const percent = number * 100;
    if (percent < 0.01) return `${percent.toFixed(4)}%`;
    if (percent < 1) return `${percent.toFixed(3)}%`;
    return `${percent.toFixed(2)}%`;
  }

  function formatPosition(variant) {
    if (!variant.chrom || !variant.pos) return "—";
    const start = fmtInt(variant.pos);
    if (variant.end && Number(variant.end) !== Number(variant.pos)) {
      return `${variant.chrom}:${start}–${fmtInt(variant.end)}`;
    }
    return `${variant.chrom}:${start}`;
  }

  function formatAlleles(variant) {
    if (variant.ref && variant.alt) return `${variant.ref} / ${variant.alt}`;
    if (variant.ref && variant.alts && variant.alts.length) {
      return `${variant.ref} / ${variant.alts.join(" / ")}`;
    }
    return variant.allele_string || "—";
  }

  function csvCell(value) {
    let text = value === null || value === undefined ? "" : String(value);
    if (/^[=+\-@]/.test(text)) text = `'${text}`;
    if (/[",\r\n]/.test(text)) text = `"${text.replace(/"/g, '""')}"`;
    return text;
  }

  function md(value) {
    return String(value ?? "")
      .replace(/\|/g, "\\|")
      .replace(/\r?\n/g, "<br>");
  }

  function fileStamp(date = new Date()) {
    return date.toISOString().replace(/[:.]/g, "-");
  }

  function statusLabel(status) {
    if (status === "available") return "Available";
    if (status === "missing") return "Missing";
    return "Not assessed";
  }

  function buildCsv(result) {
    const meta = result.meta;
    const headers = [
      "input",
      "input_type",
      "rsid",
      "gene",
      "classification_badge",
      "clinvar_category",
      "clinvar_significance",
      "clinvar_review_status",
      "clinvar_accessions",
      "clinvar_conditions",
      "vep_most_severe_consequence",
      "vep_consequence_terms",
      "impact",
      "chrom",
      "pos",
      "ref",
      "alt",
      "allele_string",
      "assembly",
      "canonical_transcript",
      "canonical_biotype",
      "mane_select",
      "transcript_count",
      "gnomad_genome_af",
      "gnomad_exome_af",
      "allele_rarity",
      "flags",
      "evidence_gaps_missing",
      "ensembl_host",
      "clinvar_source",
      "generated_at",
      "app_version",
      "methodology_version",
      "request_id",
      "disclaimer",
    ];

    const rows = (result.variants || []).map((variant) => {
      const clinvar = variant.clinvar || {};
      const frequency = variant.frequency || {};
      const mane =
        (variant.transcripts || []).find((tx) => tx.mane_select)?.mane_select || "";
      return [
        variant.input,
        variant.input_kind,
        variant.rsid,
        variant.primary_gene,
        clinvar.badge,
        clinvar.category,
        clinvar.significance_summary,
        clinvar.review_label,
        (clinvar.accessions || []).join("; "),
        (clinvar.conditions || []).join("; "),
        variant.most_severe_consequence,
        (variant.consequence_terms || []).join("; "),
        variant.impact,
        variant.chrom,
        variant.pos,
        variant.ref,
        variant.alt || (variant.alts || []).join(","),
        variant.allele_string,
        variant.assembly,
        variant.canonical_transcript,
        variant.canonical_biotype,
        mane,
        variant.transcript_count,
        frequency.gnomad_genome ?? "",
        frequency.gnomad_exome ?? "",
        frequency.rarity,
        (variant.flags || []).map((flag) => flag.message).join(" | "),
        variant.evidence_gaps
          ? `${variant.evidence_gaps.missing_count}/${variant.evidence_gaps.total}`
          : "",
        meta.ensembl_host,
        meta.clinvar_source,
        meta.generated_at,
        meta.app_version,
        meta.methodology_version,
        meta.request_id,
        meta.disclaimer,
      ];
    });

    (result.errors || []).forEach((error) => {
      const row = new Array(headers.length).fill("");
      row[0] = error.input;
      row[1] = error.kind || "error";
      row[4] = "UNRESOLVED";
      row[6] = error.message;
      row[18] = meta.assembly;
      row[28] = meta.ensembl_host;
      row[29] = meta.clinvar_source;
      row[30] = meta.generated_at;
      row[31] = meta.app_version;
      row[32] = meta.methodology_version;
      row[33] = meta.request_id;
      row[34] = meta.disclaimer;
      rows.push(row);
    });

    return [headers, ...rows].map((row) => row.map(csvCell).join(",")).join("\r\n");
  }

  function buildJson(result) {
    return JSON.stringify(
      {
        meta: {
          ...result.meta,
          export_generated_at: new Date().toISOString(),
        },
        summary: result.summary,
        variants: result.variants,
        errors: result.errors,
        warnings: result.warnings,
        disclaimer: result.meta.disclaimer,
      },
      null,
      2
    );
  }

  function buildMarkdown(result) {
    const meta = result.meta;
    const lines = [];

    lines.push("# Clinical Variant Triage & VUS Explorer — export");
    lines.push("");
    lines.push(`- **Generated (UTC):** ${meta.generated_at_display} (${meta.generated_at})`);
    lines.push(`- **Genome assembly:** ${meta.assembly} — ${meta.assembly_description || ""}`);
    lines.push(`- **Ensembl API host:** ${meta.ensembl_host}`);
    lines.push(`- **ClinVar source:** ${meta.clinvar_source}`);
    lines.push(`- **App / methodology:** v${meta.app_version} / ${meta.methodology_version}`);
    lines.push(`- **Request ID:** ${meta.request_id || "—"}`);
    lines.push("");
    lines.push(`> **Educational disclaimer.** ${meta.disclaimer}`);
    lines.push("");

    lines.push("## Summary");
    lines.push("");
    lines.push("| Metric | Count |");
    lines.push("| --- | ---: |");
    lines.push(`| Total analyzed | ${result.summary.total} |`);
    lines.push(`| Pathogenic / Likely pathogenic | ${result.summary.pathogenic} |`);
    lines.push(`| VUS or conflicting | ${result.summary.vus} |`);
    lines.push(`| Benign / Likely benign | ${result.summary.benign} |`);
    lines.push(
      `| Other / unclassified | ${(result.summary.other || 0) + (result.summary.unknown || 0)} |`
    );
    lines.push(`| Unresolved inputs | ${result.summary.failed || 0} |`);
    lines.push("");

    lines.push("## Variants");
    lines.push("");
    lines.push(
      "| Input | rsID | Gene | Badge | ClinVar | Review status | Consequence | Position | Alleles | gnomAD AF | Transcripts | Canonical |"
    );
    lines.push(
      "| --- | --- | --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- |"
    );
    (result.variants || []).forEach((variant) => {
      lines.push(
        `| ${md(variant.input)} | ${md(variant.rsid || "—")} | ${md(
          variant.primary_gene
        )} | ${md(variant.clinvar?.badge)} | ${md(
          variant.clinvar?.significance_summary
        )} | ${md(variant.clinvar?.review_label)} | ${md(
          variant.most_severe_consequence
        )} | ${md(formatPosition(variant))} | ${md(formatAlleles(variant))} | ${md(
          fmtAf(variant.frequency?.primary)
        )} | ${variant.transcript_count} | ${md(variant.canonical_transcript || "not returned")} |`
      );
    });
    lines.push("");

    const vus = (result.variants || []).filter(
      (variant) => variant.clinvar?.bucket === "vus"
    );
    if (vus.length) {
      lines.push("## Evidence gaps for VUS and conflicting variants");
      lines.push("");
      vus.forEach((variant) => {
        lines.push(`### ${variant.rsid || variant.input} · ${variant.primary_gene || "Intergenic"}`);
        lines.push("");
        lines.push(
          `- **ClinVar:** ${variant.clinvar?.significance_summary} (${variant.clinvar?.review_label})`
        );
        lines.push(`- **Consequence:** ${variant.most_severe_consequence}`);
        lines.push(
          `- **gnomAD frequency:** ${fmtAf(variant.frequency?.primary)} (${variant.frequency?.rarity})`
        );
        lines.push(
          `- **Evidence status:** ${variant.evidence_gaps?.headline || "not generated"}`
        );
        lines.push("");
        (variant.evidence_gaps?.items || []).forEach((item) => {
          lines.push(
            `  - **${item.label}** — ${statusLabel(item.status)}: ${item.detail}`
          );
        });
        lines.push("");
      });
    }

    if ((result.errors || []).length) {
      lines.push("## Unresolved inputs");
      lines.push("");
      result.errors.forEach((error) => {
        lines.push(`- \`${md(error.input)}\` — ${md(error.message)}`);
      });
      lines.push("");
    }

    if ((result.warnings || []).length) {
      lines.push("## Run notes");
      lines.push("");
      result.warnings.forEach((warning) => lines.push(`- ${md(warning)}`));
      lines.push("");
    }

    lines.push("## Disclaimer");
    lines.push("");
    lines.push(meta.disclaimer);
    lines.push("");

    return lines.join("\n");
  }

  const api = {
    fmtInt,
    fmtAf,
    formatPosition,
    formatAlleles,
    csvCell,
    md,
    fileStamp,
    buildCsv,
    buildJson,
    buildMarkdown,
  };

  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  } else {
    global.CVTExport = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
