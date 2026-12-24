"use strict";

/* ==========================================================================
   Clinical Variant Triage & VUS Explorer — frontend
   ========================================================================== */

const {
  fmtInt,
  fmtAf,
  formatPosition,
  formatAlleles,
  buildCsv,
  buildJson,
  buildMarkdown,
  fileStamp,
} = window.CVTExport;

const state = {
  meta: null,
  assembly: "GRCh38",
  result: null,
  filter: "all",
  query: "",
  loading: false,
  loadingTimer: null,
  loadingStart: 0,
  activeVariantKey: null,
  txQuery: "",
  txCanonicalOnly: false,
};

const FALLBACK_META = {
  app_name: "Clinical Variant Triage & VUS Explorer",
  app_version: "1.0.0",
  methodology_version: "2026.1",
  default_assembly: "GRCh38",
  max_variants: 200,
  assemblies: [
    {
      id: "GRCh38",
      label: "GRCh38",
      description: "Current human reference (hg38)",
      host: "https://rest.ensembl.org",
    },
    {
      id: "GRCh37",
      label: "GRCh37",
      description: "Legacy human reference (hg19)",
      host: "https://grch37.rest.ensembl.org",
    },
  ],
  presets: [
    {
      id: "mixed",
      label: "Mixed triage demo",
      description: "Pathogenic CFTR, VUS BRCA2, drug-response MTHFR, pathogenic TP53",
      variants: ["rs113993960", "rs397508023", "rs1801133", "rs28934578"],
    },
    {
      id: "vus",
      label: "VUS examples",
      description: "Four uncertain or conflicting interpretations",
      variants: ["rs397508023", "rs80357096", "rs876660199", "rs63750717"],
    },
    {
      id: "formats",
      label: "HGVS / VCF / SPDI demo",
      description: "One variant in each supported input format",
      assembly: "GRCh38",
      variants: [
        "NM_007294.4:c.68_69del",
        "7 117559591 rs113993960 TCTT T",
        "NC_000017.11:7675087:C:T",
        "rs1801133",
      ],
    },
  ],
  about_sections: [],
  data_sources: [],
  disclaimer:
    "EDUCATIONAL AND RESEARCH USE ONLY. This tool is not a medical device and does not provide a clinical diagnosis, an ACMG/AMP classification, or medical advice. Predicted molecular consequence and allele rarity are not evidence that a variant causes disease.",
  privacy_note:
    "Paste synthetic or public variants only. Never enter identifiable patient data. Submitted variants are sent to Ensembl and NCBI for annotation and are not stored by this application.",
};

const IMPACT_CLASS = {
  HIGH: "impact-high",
  MODERATE: "impact-moderate",
  LOW: "impact-low",
  MODIFIER: "impact-modifier",
};

const BADGE_CLASS = {
  pathogenic: "badge-pathogenic",
  likely_pathogenic: "badge-likely-pathogenic",
  vus: "badge-vus",
  conflicting: "badge-conflicting",
  benign: "badge-benign",
  likely_benign: "badge-likely-benign",
  other: "badge-other",
  not_provided: "badge-unknown",
  unknown: "badge-unknown",
};

const INPUT_KIND_LABEL = {
  rsid: "rsID",
  hgvs: "HGVS",
  spdi: "SPDI",
  vcf: "VCF",
};

const $ = (selector, root = document) => root.querySelector(selector);
const $$ = (selector, root = document) => Array.from(root.querySelectorAll(selector));

/* --------------------------------------------------------------------------
   Utilities
   -------------------------------------------------------------------------- */

function esc(value) {
  return String(value ?? "").replace(/[&<>"']/g, (character) => {
    switch (character) {
      case "&":
        return "&amp;";
      case "<":
        return "&lt;";
      case ">":
        return "&gt;";
      case '"':
        return "&quot;";
      default:
        return "&#39;";
    }
  });
}

function formatElapsed(ms) {
  if (ms === null || ms === undefined) return "—";
  if (ms < 1000) return `${ms} ms`;
  return `${(ms / 1000).toFixed(1)} s`;
}

function displayId(variant) {
  return variant.rsid || variant.input;
}

function variantHaystack(variant) {
  const parts = [
    variant.input,
    variant.rsid,
    variant.primary_gene,
    ...(variant.gene_symbols || []),
    variant.most_severe_consequence,
    ...(variant.consequence_terms || []),
    variant.clinvar?.badge,
    variant.clinvar?.significance_summary,
    variant.clinvar?.review_label,
    ...(variant.clinvar?.conditions || []),
    ...(variant.flags || []).map((flag) => flag.message),
    ...(variant.clinvar?.notes || []),
  ];
  return parts.filter(Boolean).join(" ").toLowerCase();
}

function matchesFilter(variant) {
  const bucket = variant.clinvar?.bucket || "unknown";
  switch (state.filter) {
    case "pathogenic":
      if (bucket !== "pathogenic") return false;
      break;
    case "vus":
      if (bucket !== "vus") return false;
      break;
    case "benign":
      if (bucket !== "benign") return false;
      break;
    case "other":
      if (bucket !== "other" && bucket !== "unknown") return false;
      break;
    default:
      break;
  }
  if (!state.query) return true;
  const haystack = variantHaystack(variant);
  return state.query
    .toLowerCase()
    .split(/\s+/)
    .filter(Boolean)
    .every((term) => haystack.includes(term));
}

function badgeClass(category) {
  return BADGE_CLASS[category] || "badge-unknown";
}

function impactChip(impact) {
  const value = (impact || "MODIFIER").toUpperCase();
  const cls = IMPACT_CLASS[value] || "impact-modifier";
  return `<span class="chip chip-impact ${cls}">${esc(value)}</span>`;
}

function statusLabel(status) {
  if (status === "available") return "Available";
  if (status === "missing") return "Missing";
  return "Not assessed";
}

function statusIcon(status) {
  if (status === "available") return "✓";
  if (status === "missing") return "!";
  return "–";
}

function safeUrl(url) {
  const value = String(url || "");
  return /^https:\/\/[a-z0-9.-]+/i.test(value) ? value : "";
}

async function fetchJSON(url, options = {}) {
  const response = await fetch(url, options);
  let payload = null;
  try {
    payload = await response.json();
  } catch {
    payload = null;
  }
  if (!response.ok) {
    const message =
      (payload && (payload.error || payload.message)) ||
      `Request failed with HTTP ${response.status}.`;
    const error = new Error(message);
    error.status = response.status;
    error.payload = payload;
    throw error;
  }
  return payload;
}

/* --------------------------------------------------------------------------
   Init
   -------------------------------------------------------------------------- */

document.addEventListener("DOMContentLoaded", init);

async function init() {
  bindEvents();
  renderAbout();

  try {
    state.meta = await fetchJSON("/api/meta");
  } catch (error) {
    state.meta = FALLBACK_META;
    showToast("Could not load app metadata; using built-in defaults.", "warn");
  }

  const meta = state.meta || FALLBACK_META;
  const saved = safeStorageGet("cvt.assembly");
  const initial = meta.assemblies.some((item) => item.id === saved)
    ? saved
    : meta.default_assembly || "GRCh38";
  setAssembly(initial, { notify: false });

  renderPresets();
  updateLineCount();
  renderSummary();
  renderFilters();
  renderCards();
  renderVus();
  renderErrors();
  renderProvenance();
  setExportEnabled(false);
  updateStaleBanner();
  renderAbout();

  const footerVersion = $("#footer-version");
  if (footerVersion) footerVersion.textContent = `v${meta.app_version || "1.0.0"}`;
  const disclaimer = $("#disclaimer");
  if (disclaimer && meta.disclaimer) {
    disclaimer.innerHTML = `<strong>Educational use only.</strong> ${esc(meta.disclaimer)}`;
  }

  const presetId = new URLSearchParams(window.location.search).get("preset");
  if (presetId && (meta.presets || []).some((preset) => preset.id === presetId)) {
    setTimeout(() => applyPreset(presetId), 0);
  }
}

function safeStorageGet(key) {
  try {
    return window.localStorage.getItem(key);
  } catch {
    return null;
  }
}

function safeStorageSet(key, value) {
  try {
    window.localStorage.setItem(key, value);
  } catch {
    /* storage may be unavailable; the app still works */
  }
}

function bindEvents() {
  $$("[data-assembly]").forEach((button) => {
    button.addEventListener("click", () => setAssembly(button.dataset.assembly));
  });

  $("#run-btn").addEventListener("click", runTriage);
  $("#clear-btn").addEventListener("click", clearAll);
  $("#variant-input").addEventListener("input", updateLineCount);
  $("#variant-input").addEventListener("keydown", (event) => {
    if ((event.metaKey || event.ctrlKey) && event.key === "Enter") {
      event.preventDefault();
      runTriage();
    }
  });

  $("#presets").addEventListener("click", (event) => {
    const button = event.target.closest("[data-preset]");
    if (button) applyPreset(button.dataset.preset);
  });

  $("#filter-pills").addEventListener("click", (event) => {
    const pill = event.target.closest("[data-filter]");
    if (!pill) return;
    state.filter = pill.dataset.filter;
    renderFilters();
    renderCards();
  });

  let searchTimer = null;
  $("#search").addEventListener("input", (event) => {
    clearTimeout(searchTimer);
    searchTimer = setTimeout(() => {
      state.query = event.target.value.trim();
      renderCards();
    }, 140);
  });

  $("#variant-grid").addEventListener("click", (event) => {
    const transcriptButton = event.target.closest("[data-transcripts]");
    if (transcriptButton) {
      openTranscripts(transcriptButton.dataset.transcripts);
      return;
    }
    const gapButton = event.target.closest("[data-gap-key]");
    if (gapButton) {
      highlightVus(gapButton.dataset.gapKey);
      return;
    }
    const clearButton = event.target.closest("[data-clear-filters]");
    if (clearButton) {
      state.filter = "all";
      state.query = "";
      $("#search").value = "";
      renderFilters();
      renderCards();
    }
  });

  $("#about-btn").addEventListener("click", () => {
    const dialog = $("#about-dialog");
    if (dialog && typeof dialog.showModal === "function") dialog.showModal();
  });

  $$("[data-close-dialog]").forEach((button) => {
    button.addEventListener("click", () => closeDialog(button.dataset.closeDialog));
  });

  $$("dialog").forEach((dialog) => {
    dialog.addEventListener("click", (event) => {
      if (event.target === dialog) dialog.close();
    });
  });

  $("#transcript-dialog").addEventListener("close", () => {
    state.activeVariantKey = null;
    state.txQuery = "";
    state.txCanonicalOnly = false;
    const toggle = $("#tx-canonical-toggle");
    if (toggle) toggle.setAttribute("aria-pressed", "false");
    const search = $("#tx-search");
    if (search) search.value = "";
  });

  $("#tx-search").addEventListener("input", (event) => {
    state.txQuery = event.target.value.trim();
    renderTranscriptList();
  });

  const canonicalToggle = $("#tx-canonical-toggle");
  if (canonicalToggle) {
    canonicalToggle.addEventListener("click", () => {
      state.txCanonicalOnly = !state.txCanonicalOnly;
      canonicalToggle.setAttribute("aria-pressed", String(state.txCanonicalOnly));
      renderTranscriptList();
    });
  }

  $("#rerun-btn").addEventListener("click", runTriage);
  $("#export-csv").addEventListener("click", exportCsv);
  $("#export-json").addEventListener("click", exportJson);
  $("#export-md").addEventListener("click", exportMarkdown);
}

/* --------------------------------------------------------------------------
   Assembly + presets
   -------------------------------------------------------------------------- */

function setAssembly(assembly, { notify = true } = {}) {
  const meta = state.meta || FALLBACK_META;
  const config = meta.assemblies.find((item) => item.id === assembly) || meta.assemblies[0];
  if (!config) return;
  const changed = state.assembly !== config.id;
  state.assembly = config.id;
  safeStorageSet("cvt.assembly", config.id);

  $$("[data-assembly]").forEach((button) => {
    button.setAttribute("aria-pressed", String(button.dataset.assembly === config.id));
  });

  const host = String(config.host || "").replace(/^https?:\/\//, "");
  const header = $("#header-assembly-text");
  if (header) header.textContent = `${config.id} · ${host}`;

  const note = $("#assembly-note");
  if (note) {
    note.innerHTML = `Coordinates are interpreted on <strong>${esc(
      config.id
    )}</strong> (${esc(config.description || "")}) through <code>${esc(
      host
    )}</code>. Assemblies are never mixed or converted.`;
  }

  updateStaleBanner();
  if (changed && notify) {
    showToast(
      `Reference assembly set to ${config.id}. ${state.result ? "Re-run triage to refresh results." : ""}`.trim(),
      "info"
    );
  }
}

function renderPresets() {
  const meta = state.meta || FALLBACK_META;
  const container = $("#presets");
  if (!container) return;
  container.innerHTML = (meta.presets || [])
    .map(
      (preset) => `
        <button type="button" class="preset-btn" data-preset="${esc(preset.id)}" title="${esc(
          preset.description || ""
        )}">
          <strong>${esc(preset.label)}</strong>
          <span>${esc(preset.description || "")}</span>
        </button>`
    )
    .join("");
}

function applyPreset(id) {
  const meta = state.meta || FALLBACK_META;
  const preset = (meta.presets || []).find((item) => item.id === id);
  if (!preset) return;
  if (preset.assembly && preset.assembly !== state.assembly) {
    setAssembly(preset.assembly, { notify: false });
    showToast(`Switched to ${preset.assembly} for this preset.`, "info");
  }
  const input = $("#variant-input");
  input.value = (preset.variants || []).join("\n");
  updateLineCount();
  runTriage();
}

/* --------------------------------------------------------------------------
   Input
   -------------------------------------------------------------------------- */

function countLines(text) {
  return text
    .split(/\r?\n/)
    .map((line) => line.trim())
    .filter((line) => line && !line.startsWith("#") && !line.startsWith("//")).length;
}

function updateLineCount() {
  const input = $("#variant-input");
  const count = countLines(input.value);
  const max = (state.meta || FALLBACK_META).max_variants || 200;
  const label = $("#line-count");
  label.textContent = `${count} / ${max} variants`;
  label.classList.toggle("over-limit", count > max);
  $(".textarea-wrap").classList.toggle("over-limit", count > max);
  $("#run-btn").disabled = state.loading || count === 0 || count > max;
  if (count <= max) hideInputError();
  if (count > max) {
    showInputError(
      `${count} variants entered; the limit is ${max} per run. Split the list and try again.`
    );
  }
}

function showInputError(message) {
  const panel = $("#input-error");
  panel.textContent = message;
  panel.hidden = false;
}

function hideInputError() {
  const panel = $("#input-error");
  panel.hidden = true;
  panel.textContent = "";
}

function clearAll() {
  $("#variant-input").value = "";
  state.result = null;
  state.filter = "all";
  state.query = "";
  $("#search").value = "";
  updateLineCount();
  hideInputError();
  renderSummary();
  renderFilters();
  renderCards();
  renderVus();
  renderErrors();
  renderProvenance();
  setExportEnabled(false);
  updateStaleBanner();
  $("#variant-input").focus();
  showToast("Workspace cleared. Nothing was stored.", "info");
}

/* --------------------------------------------------------------------------
   Run triage
   -------------------------------------------------------------------------- */

async function runTriage() {
  if (state.loading) return;
  const input = $("#variant-input").value;
  const count = countLines(input);
  const max = (state.meta || FALLBACK_META).max_variants || 200;

  if (count === 0) {
    showInputError("Paste at least one variant before running triage.");
    $("#variant-input").focus();
    return;
  }
  if (count > max) {
    showInputError(`${count} variants entered; the limit is ${max} per run.`);
    return;
  }

  hideInputError();
  setLoading(true);

  try {
    const payload = await fetchJSON("/api/triage", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ assembly: state.assembly, input }),
    });
    state.result = payload;
    state.filter = "all";
    state.query = "";
    $("#search").value = "";
    renderSummary();
    renderFilters();
    renderCards();
    renderVus();
    renderErrors();
    renderProvenance();
    setExportEnabled((payload.variants || []).length > 0);
    updateStaleBanner();
    scrollToSection("#summary-section");

    const drawerId = new URLSearchParams(window.location.search).get("drawer");
    if (drawerId) {
      const target = (payload.variants || []).find(
        (variant) =>
          variant.key === drawerId ||
          variant.rsid === drawerId.toLowerCase() ||
          variant.input === drawerId
      );
      if (target) setTimeout(() => openTranscripts(target.key), 120);
    }

    const total = payload.summary?.total || 0;
    if (payload.errors && payload.errors.length) {
      showToast(
        `Triaged ${total} variant(s); ${payload.errors.length} input(s) could not be resolved.`,
        "warn"
      );
    } else {
      showToast(`Triaged ${total} variant(s) on ${payload.meta.assembly}.`, "success");
    }
  } catch (error) {
    const message = error.message || "Triage failed.";
    showInputError(message);
    showToast(message, "error");
    renderErrors(
      [
        {
          input: "(request)",
          kind: "error",
          message,
        },
      ],
      ["No results were produced. Existing results, if any, were left unchanged."]
    );
  } finally {
    setLoading(false);
  }
}

function setLoading(loading) {
  state.loading = loading;
  const runButton = $("#run-btn");
  runButton.classList.toggle("is-loading", loading);
  runButton.disabled = loading;
  $(".btn-label", runButton).textContent = loading ? "Triaging…" : "Run Triage";
  $("#clear-btn").disabled = loading;

  const panel = $("#loading-panel");
  const empty = $("#results-empty");
  const grid = $("#variant-grid");

  if (loading) {
    panel.hidden = false;
    empty.hidden = true;
    grid.style.display = "none";
    $("#loading-title").textContent = `Annotating variants on ${state.assembly}…`;
    $("#loading-elapsed").textContent = "0.0";
    state.loadingStart = performance.now();
    clearInterval(state.loadingTimer);
    state.loadingTimer = setInterval(() => {
      const seconds = (performance.now() - state.loadingStart) / 1000;
      $("#loading-elapsed").textContent = seconds.toFixed(1);
    }, 150);
  } else {
    panel.hidden = true;
    grid.style.display = "";
    empty.hidden = Boolean(state.result);
    clearInterval(state.loadingTimer);
    state.loadingTimer = null;
    updateLineCount();
  }
}

function scrollToSection(selector) {
  const target = document.querySelector(selector);
  if (!target) return;
  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  target.scrollIntoView({ behavior: reduced ? "auto" : "smooth", block: "start" });
}

/* --------------------------------------------------------------------------
   Summary + filters
   -------------------------------------------------------------------------- */

function renderSummary() {
  const result = state.result;
  const summary = result?.summary || {
    total: 0,
    pathogenic: 0,
    vus: 0,
    benign: 0,
    other: 0,
    unknown: 0,
    failed: 0,
  };

  $("#stat-total").textContent = fmtInt(summary.total);
  $("#stat-pathogenic").textContent = fmtInt(summary.pathogenic);
  $("#stat-vus").textContent = fmtInt(summary.vus);
  $("#stat-benign").textContent = fmtInt(summary.benign);

  $("#stat-total-caption").textContent = result
    ? `${summary.total} analyzed · ${summary.failed || 0} unresolved`
    : "No run yet";
  $("#stat-pathogenic-caption").textContent = result
    ? "ClinVar pathogenic / likely pathogenic"
    : "ClinVar P/LP";
  $("#stat-vus-caption").textContent = result
    ? `${summary.vus} uncertain or conflicting`
    : "Uncertain or conflicting";
  $("#stat-benign-caption").textContent = result
    ? "ClinVar benign / likely benign"
    : "ClinVar B/LB";

  const meta = $("#result-meta");
  if (!result) {
    meta.textContent = "Run a triage to populate the summary and filters.";
    return;
  }

  const otherCount = (summary.other || 0) + (summary.unknown || 0);
  const warnings = (result.warnings || []).length;
  const elapsed = formatElapsed(result.meta.elapsed_ms);
  const timing =
    summary.total > 0 && Number(result.meta.elapsed_ms) < 10 ? `${elapsed} · cached` : elapsed;
  meta.innerHTML = `Analyzed <strong>${fmtInt(summary.total)}</strong> variant(s) on <strong>${esc(
    result.meta.assembly
  )}</strong> in <strong>${esc(timing)}</strong> · Ensembl host <code>${esc(
    String(result.meta.ensembl_host || "").replace(/^https?:\/\//, "")
  )}</code> · ${esc(result.meta.generated_at_display || result.meta.generated_at)} · Other/unknown: ${fmtInt(
    otherCount
  )}${warnings ? ` · ${warnings} run note(s)` : ""}`;
}

function renderFilters() {
  const summary = state.result?.summary || {
    total: 0,
    pathogenic: 0,
    vus: 0,
    benign: 0,
    other: 0,
    unknown: 0,
  };
  const counts = {
    all: summary.total || 0,
    pathogenic: summary.pathogenic || 0,
    vus: summary.vus || 0,
    benign: summary.benign || 0,
    other: (summary.other || 0) + (summary.unknown || 0),
  };
  $$("#filter-pills [data-filter]").forEach((pill) => {
    const key = pill.dataset.filter;
    const count = counts[key] || 0;
    const badge = $(".pill-count", pill);
    if (badge) badge.textContent = String(count);
    pill.setAttribute("aria-pressed", String(state.filter === key));
  });
}

/* --------------------------------------------------------------------------
   Variant cards
   -------------------------------------------------------------------------- */

function renderCards() {
  const grid = $("#variant-grid");
  const empty = $("#results-empty");
  const result = state.result;

  if (!result) {
    grid.innerHTML = "";
    empty.hidden = false;
    return;
  }

  empty.hidden = true;
  const variants = (result.variants || []).filter(matchesFilter);

  if (!variants.length) {
    const total = (result.variants || []).length;
    grid.innerHTML = `
      <div class="filtered-empty">
        <p><strong>No variants match this filter${state.query ? " and search" : ""}.</strong></p>
        <p>${fmtInt(total)} variant(s) are available in this run.</p>
        <button type="button" class="btn btn-small" data-clear-filters>Clear filters</button>
      </div>`;
    return;
  }

  grid.innerHTML = variants.map(variantCard).join("");
}

function variantCard(variant) {
  const clinvar = variant.clinvar || {};
  const notes = clinvar.notes || [];
  const flags = variant.flags || [];
  const flagWarning = flags.find((flag) => flag.severity === "warning" || flag.severity === "error");
  const primaryNote =
    notes[0] ||
    flagWarning?.message ||
    "Predicted consequence and allele rarity are not proof of pathogenicity. Check ClinVar review status and primary evidence before use.";
  const noteClass = notes.length ? "info" : flagWarning ? "warn" : "neutral";
  const gene = variant.primary_gene || "Intergenic";
  const geneSub = variant.rsid && variant.input !== variant.rsid ? variant.rsid : "";
  const frequency = variant.frequency || {};
  const links = variant.links || {};

  const linkItems = [
    links.clinvar ? `<a href="${esc(safeUrl(links.clinvar))}" target="_blank" rel="noopener noreferrer">ClinVar <svg class="icon" aria-hidden="true"><use href="#i-external"></use></svg></a>` : "",
    links.gnomad ? `<a href="${esc(safeUrl(links.gnomad))}" target="_blank" rel="noopener noreferrer">gnomAD <svg class="icon" aria-hidden="true"><use href="#i-external"></use></svg></a>` : "",
    links.ensembl ? `<a href="${esc(safeUrl(links.ensembl))}" target="_blank" rel="noopener noreferrer">Ensembl <svg class="icon" aria-hidden="true"><use href="#i-external"></use></svg></a>` : "",
  ]
    .filter(Boolean)
    .join("");

  const gapLink = clinvar.is_vus
    ? `<button type="button" class="btn btn-small" data-gap-key="${esc(variant.key)}">Evidence gaps</button>`
    : "";

  const canonical = variant.canonical_transcript
    ? `${esc(variant.canonical_transcript)} <span class="muted">· ${esc(
        variant.canonical_biotype || "biotype unknown"
      )}</span>`
    : `<span class="muted">not returned</span>`;

  return `
    <article class="variant-card" data-key="${esc(variant.key)}">
      <div class="variant-top">
        <div class="variant-id">
          <span class="mono">${esc(displayId(variant))}</span>
          <span class="input-kind">${esc(INPUT_KIND_LABEL[variant.input_kind] || variant.input_kind)}</span>
        </div>
        <span class="badge ${badgeClass(clinvar.category)}">${esc(clinvar.badge || "UNKNOWN")}</span>
      </div>

      <h3 class="gene">
        ${esc(gene)}
        ${geneSub ? `<span class="gene-sub">${esc(geneSub)}</span>` : ""}
      </h3>

      <div class="consequence-row">
        <span class="chip chip-consequence">${esc(variant.most_severe_consequence || "unknown")}</span>
        ${impactChip(variant.impact)}
        ${
          variant.input !== displayId(variant)
            ? `<span class="chip" title="Submitted input">${esc(variant.input)}</span>`
            : ""
        }
      </div>

      <dl class="variant-facts">
        <div>
          <dt>Position (${esc(variant.assembly)})</dt>
          <dd class="mono">${esc(formatPosition(variant))}</dd>
        </div>
        <div>
          <dt>Alleles</dt>
          <dd class="mono">${esc(formatAlleles(variant))}</dd>
        </div>
        <div>
          <dt>ClinVar</dt>
          <dd>${esc(clinvar.significance_summary || "No record")} <span class="muted">· ${esc(
            clinvar.review_label || "no review status"
          )}</span></dd>
        </div>
        <div>
          <dt>gnomAD frequency</dt>
          <dd>${esc(fmtAf(frequency.primary))} <span class="muted">· ${esc(
            frequency.rarity || "unknown"
          )}</span></dd>
        </div>
        <div>
          <dt>Canonical transcript</dt>
          <dd class="mono">${canonical}</dd>
        </div>
        <div>
          <dt>Transcripts returned</dt>
          <dd>${fmtInt(variant.transcript_count)} <span class="muted">consequences</span></dd>
        </div>
      </dl>

      ${primaryNote ? `<p class="card-note ${noteClass}">${esc(primaryNote)}</p>` : ""}

      <div class="variant-footer">
        <button type="button" class="btn-transcript" data-transcripts="${esc(variant.key)}">
          <svg class="icon" aria-hidden="true"><use href="#i-transcript"></use></svg>
          Inspect transcripts
          <span class="count">${fmtInt(variant.transcript_count)}</span>
        </button>
        <div class="card-links">${gapLink}${linkItems}</div>
      </div>
    </article>`;
}

/* --------------------------------------------------------------------------
   VUS section
   -------------------------------------------------------------------------- */

function renderVus() {
  const container = $("#vus-grid");
  const countLabel = $("#vus-count");
  const result = state.result;

  if (!result) {
    countLabel.textContent = "0 VUS in this run";
    container.innerHTML =
      '<div class="vus-empty">Run a triage to generate a gap card for every VUS or conflicting variant.</div>';
    return;
  }

  const vusVariants = (result.variants || []).filter(
    (variant) => variant.clinvar?.bucket === "vus"
  );
  countLabel.textContent = `${vusVariants.length} VUS or conflicting in this run`;

  if (!vusVariants.length) {
    container.innerHTML =
      '<div class="vus-empty">No VUS or conflicting variants in this run. The explanation above still applies to any uncertain variant you add later.</div>';
    return;
  }

  container.innerHTML = vusVariants.map(vusCard).join("");
}

function vusCard(variant) {
  const clinvar = variant.clinvar || {};
  const gaps = variant.evidence_gaps;
  const items = gaps?.items || [];
  const links = variant.links || {};

  const gapItems = items
    .map(
      (item) => `
        <li class="gap gap-${esc(item.status)}">
          <span class="gap-icon" aria-hidden="true">${esc(statusIcon(item.status))}</span>
          <div>
            <strong>${esc(item.label)} <span class="muted">· ${esc(statusLabel(item.status))}</span></strong>
            <p>${esc(item.detail)}</p>
          </div>
        </li>`
    )
    .join("");

  const clinvarLink = links.clinvar
    ? `<a href="${esc(safeUrl(links.clinvar))}" target="_blank" rel="noopener noreferrer">Open in ClinVar <svg class="icon" aria-hidden="true"><use href="#i-external"></use></svg></a>`
    : "";

  return `
    <article class="vus-card" id="vus-${esc(variant.key)}" data-key="${esc(variant.key)}">
      <div class="vus-card-head">
        <div>
          <span class="mono">${esc(variant.input)}</span>
          <h4>${esc(variant.primary_gene || "Intergenic")}</h4>
        </div>
        <span class="badge ${badgeClass(clinvar.category)}">${esc(clinvar.badge || "VUS")}</span>
      </div>
      <p class="vus-summary">
        ClinVar: <strong>${esc(clinvar.significance_summary || "No record")}</strong>
        · ${esc(clinvar.review_label || "review status unavailable")}
        ${clinvarLink ? ` · ${clinvarLink}` : ""}
      </p>
      <p class="vus-summary">
        Consequence: <strong>${esc(variant.most_severe_consequence || "unknown")}</strong>
        · gnomAD: <strong>${esc(fmtAf(variant.frequency?.primary))}</strong>
        · ${esc(variant.frequency?.rarity || "unknown")}
      </p>
      ${
        gaps
          ? `<span class="vus-headline"><svg class="icon" aria-hidden="true"><use href="#i-alert"></use></svg>${esc(
              gaps.headline
            )}</span>`
          : ""
      }
      <ul class="gap-list">${gapItems}</ul>
      <div class="vus-reminder">
        Treat this variant as uncertain. Do not act clinically on this variant alone, and do not
        upgrade a VUS because the consequence sounds severe or the allele is rare.
      </div>
    </article>`;
}

function highlightVus(key) {
  const card = document.getElementById(`vus-${key}`);
  if (!card) {
    showToast("No VUS card exists for this variant in the current run.", "warn");
    return;
  }
  scrollToSection(`#vus-${key}`);
  card.classList.remove("flash");
  void card.offsetWidth;
  card.classList.add("flash");
  setTimeout(() => card.classList.remove("flash"), 1600);
}

/* --------------------------------------------------------------------------
   Errors + provenance
   -------------------------------------------------------------------------- */

function renderErrors(errorsOverride = null, warningsOverride = null) {
  const panel = $("#error-panel");
  const list = $("#error-list");
  const errors = errorsOverride || state.result?.errors || [];
  const warnings = warningsOverride || state.result?.warnings || [];

  if (!errors.length && !warnings.length) {
    panel.hidden = true;
    list.innerHTML = "";
    return;
  }

  const heading = panel.querySelector("h3");
  heading.textContent = errors.length
    ? "Inputs that could not be resolved"
    : "Notes from this run";

  const items = [
    ...warnings.map((warning) => `<li><strong>Note:</strong> ${esc(warning)}</li>`),
    ...errors.map(
      (error) =>
        `<li><span class="mono">${esc(error.input || "(input)")}</span> — ${esc(
          error.message || "Unknown error"
        )}</li>`
    ),
  ];
  list.innerHTML = items.join("");
  panel.hidden = false;
}

function renderProvenance() {
  const result = state.result;
  const meta = state.meta || FALLBACK_META;
  const values = {
    "prov-assembly": result
      ? `${result.meta.assembly} · ${result.meta.assembly_description || ""}`
      : "—",
    "prov-host": result ? result.meta.ensembl_host : "—",
    "prov-clinvar": result ? result.meta.clinvar_source : "—",
    "prov-time": result ? result.meta.generated_at_display : "—",
    "prov-version": result
      ? `v${result.meta.app_version} · methodology ${result.meta.methodology_version}`
      : `v${meta.app_version} · methodology ${meta.methodology_version}`,
    "prov-request": result ? result.meta.request_id || "—" : "—",
  };
  Object.entries(values).forEach(([id, value]) => {
    const element = document.getElementById(id);
    if (element) element.textContent = value;
  });
}

function setExportEnabled(enabled) {
  ["#export-csv", "#export-json", "#export-md"].forEach((selector) => {
    const button = $(selector);
    if (button) button.disabled = !enabled;
  });
}

function updateStaleBanner() {
  const banner = $("#stale-banner");
  const text = $("#stale-text");
  if (!banner || !text) return;
  if (state.result && state.result.meta.assembly !== state.assembly) {
    text.innerHTML = `These results were generated on <strong>${esc(
      state.result.meta.assembly
    )}</strong>, but you selected <strong>${esc(
      state.assembly
    )}</strong>. Re-run triage so coordinates and ClinVar records are not mixed across assemblies.`;
    banner.hidden = false;
  } else {
    banner.hidden = true;
  }
}

/* --------------------------------------------------------------------------
   Transcript drawer
   -------------------------------------------------------------------------- */

function openTranscripts(key) {
  const variant = (state.result?.variants || []).find((item) => item.key === key);
  if (!variant) return;
  state.activeVariantKey = key;
  state.txQuery = "";
  state.txCanonicalOnly = false;
  const search = $("#tx-search");
  if (search) search.value = "";
  const toggle = $("#tx-canonical-toggle");
  if (toggle) toggle.setAttribute("aria-pressed", "false");

  $("#transcript-eyebrow").textContent = `Transcript consequences · ${variant.assembly}`;
  $("#transcript-title").textContent = `${displayId(variant)} · ${variant.primary_gene || "Intergenic"}`;
  $("#transcript-sub").textContent = [
    variant.input !== displayId(variant) ? `Input: ${variant.input}` : "",
    formatPosition(variant),
    `Alleles: ${formatAlleles(variant)}`,
    `ClinVar: ${variant.clinvar?.badge || "unknown"}`,
  ]
    .filter(Boolean)
    .join(" · ");

  const canonical = variant.canonical_transcript
    ? `${variant.canonical_transcript} (${variant.canonical_biotype || "biotype unknown"})`
    : "not returned";
  const mane =
    (variant.transcripts || []).find((tx) => tx.mane_select)?.mane_select || "not available";

  $("#transcript-summary").innerHTML = `
    <div class="summary-stat"><span>Transcripts</span><span>${fmtInt(
      variant.transcript_count
    )}</span></div>
    <div class="summary-stat"><span>Canonical</span><span>${esc(canonical)}</span></div>
    <div class="summary-stat"><span>MANE Select</span><span>${esc(mane)}</span></div>
    <div class="summary-stat"><span>Consequence</span><span>${esc(
      variant.most_severe_consequence || "unknown"
    )}</span></div>`;

  renderTranscriptList();

  const dialog = $("#transcript-dialog");
  if (dialog && typeof dialog.showModal === "function") {
    dialog.showModal();
    setTimeout(() => $("#tx-search")?.focus(), 60);
  }
}

function renderTranscriptList() {
  const variant = (state.result?.variants || []).find(
    (item) => item.key === state.activeVariantKey
  );
  const list = $("#transcript-list");
  const visible = $("#tx-visible");
  if (!variant) {
    list.innerHTML = "";
    if (visible) visible.textContent = "";
    return;
  }

  const transcripts = variant.transcripts || [];
  if (!transcripts.length) {
    const message =
      variant.flags?.find((flag) => flag.code === "intergenic" || flag.code === "no_transcripts")
        ?.message ||
      "Ensembl VEP returned no transcript consequences for this variant. This can indicate an assembly mismatch or an unsupported position.";
    list.innerHTML = `<div class="tx-empty"><strong>No transcript consequences.</strong><br>${esc(
      message
    )}</div>`;
    if (visible) visible.textContent = "0 transcripts";
    return;
  }

  const query = state.txQuery.toLowerCase();
  const filtered = transcripts.filter((tx) => {
    if (state.txCanonicalOnly && !tx.is_canonical) return false;
    if (!query) return true;
    const haystack = [
      tx.transcript_id,
      tx.gene_symbol,
      tx.biotype,
      tx.impact,
      tx.hgvsc,
      tx.hgvsp,
      tx.mane_select,
      ...(tx.consequence_terms || []),
    ]
      .filter(Boolean)
      .join(" ")
      .toLowerCase();
    return query
      .split(/\s+/)
      .filter(Boolean)
      .every((term) => haystack.includes(term));
  });

  const multiAllelic =
    (variant.alts || []).length > 1 ||
    String(variant.allele_string || "").split("/").length > 2;
  const intro = `<div class="tx-intro">Showing ${fmtInt(filtered.length)} of ${fmtInt(
    transcripts.length
  )} transcript consequences returned by Ensembl VEP. Canonical transcripts are highlighted with a
    blue edge, and the biotype is shown for every transcript. Predicted consequences are not clinical
    classifications.${
      multiAllelic
        ? " This rsID has multiple ALT alleles, so a transcript can appear once per allele; the variant allele is shown on each entry."
        : ""
    }</div>`;

  const cards = filtered
    .map((tx) => transcriptCard(tx, variant))
    .join("");

  list.innerHTML =
    intro +
    (filtered.length
      ? cards
      : `<div class="tx-no-match">No transcripts match this filter.</div>`);

  if (visible) {
    visible.textContent = `${fmtInt(filtered.length)} of ${fmtInt(transcripts.length)}`;
  }
}

function transcriptCard(tx, variant) {
  const isPrimary =
    variant.canonical_transcript && tx.transcript_id === variant.canonical_transcript;
  const classes = [
    "transcript",
    tx.is_canonical ? "is-canonical" : "",
    isPrimary ? "is-primary" : "",
  ]
    .filter(Boolean)
    .join(" ");

  const tags = [];
  if (tx.is_canonical) tags.push('<span class="tag tag-canonical">CANONICAL</span>');
  if (isPrimary) tags.push('<span class="tag tag-primary">PRIMARY</span>');
  if (tx.mane_select) tags.push(`<span class="tag tag-mane">MANE SELECT · ${esc(tx.mane_select)}</span>`);
  if (tx.biotype) tags.push(`<span class="tag tag-biotype">${esc(tx.biotype)}</span>`);

  const consequenceTags = (tx.consequence_terms || [])
    .map((term) => `<span class="tag">${esc(term)}</span>`)
    .join("");

  const facts = [];
  if (tx.hgvsc) facts.push(["HGVSc", tx.hgvsc, true]);
  if (tx.hgvsp) facts.push(["HGVSp", tx.hgvsp, true]);
  if (tx.variant_allele) facts.push(["Variant allele", tx.variant_allele, true]);
  if (tx.sift_prediction) {
    facts.push([
      "SIFT",
      `${tx.sift_prediction}${tx.sift_score !== null && tx.sift_score !== undefined ? ` (${tx.sift_score})` : ""}`,
      false,
    ]);
  }
  if (tx.polyphen_prediction) {
    facts.push([
      "PolyPhen-2",
      `${tx.polyphen_prediction}${
        tx.polyphen_score !== null && tx.polyphen_score !== undefined
          ? ` (${tx.polyphen_score})`
          : ""
      }`,
      false,
    ]);
  }
  if (tx.exon) facts.push(["Exon", tx.exon, false]);
  if (tx.intron) facts.push(["Intron", tx.intron, false]);
  if (tx.protein_start) {
    facts.push([
      "Protein position",
      `${tx.protein_start}${tx.protein_end && tx.protein_end !== tx.protein_start ? `–${tx.protein_end}` : ""}`,
      false,
    ]);
  }
  if (tx.amino_acids) facts.push(["Amino acids", tx.amino_acids, true]);
  if (tx.cdna_start) {
    facts.push([
      "cDNA position",
      `${tx.cdna_start}${tx.cdna_end && tx.cdna_end !== tx.cdna_start ? `–${tx.cdna_end}` : ""}`,
      false,
    ]);
  }
  if (tx.cds_start) {
    facts.push([
      "CDS position",
      `${tx.cds_start}${tx.cds_end && tx.cds_end !== tx.cds_start ? `–${tx.cds_end}` : ""}`,
      false,
    ]);
  }
  if (tx.tsl) facts.push(["TSL", tx.tsl, false]);
  if (tx.flags && tx.flags.length) facts.push(["Flags", tx.flags.join(", "), false]);

  const factsHtml = facts
    .map(([label, value, mono]) => {
      const wide = ["HGVSc", "HGVSp", "Flags", "Variant allele"].includes(label);
      return `<div class="${wide ? "tx-fact-wide" : ""}"><dt>${esc(label)}</dt><dd class="${
        mono ? "mono" : ""
      }">${esc(value)}</dd></div>`;
    })
    .join("");

  return `
    <article class="${classes}">
      <div class="tx-head">
        <div class="tx-id-wrap">
          <span class="tx-id">${esc(tx.transcript_id)}</span>
          <span class="tx-gene">${esc(tx.gene_symbol || "")}</span>
        </div>
        ${impactChip(tx.impact)}
      </div>
      <div class="tags">${tags.join("")}${consequenceTags}</div>
      ${factsHtml ? `<dl class="tx-facts">${factsHtml}</dl>` : ""}
    </article>`;
}

function closeDialog(id) {
  const dialog = document.getElementById(id);
  if (dialog && dialog.open) dialog.close();
}

/* --------------------------------------------------------------------------
   About modal
   -------------------------------------------------------------------------- */

function renderAbout() {
  const body = $("#about-body");
  if (!body) return;
  const meta = state.meta || FALLBACK_META;

  const sections = (meta.about_sections || [])
    .map(
      (section) => `
        <section class="about-section">
          <h3>${esc(section.title)}</h3>
          <p>${esc(section.body)}</p>
        </section>`
    )
    .join("");

  const sources = (meta.data_sources || [])
    .map(
      (source) => `
        <div class="source-card">
          <strong>${esc(source.name)}</strong>
          <span>${esc(source.detail)}</span>
          ${
            source.url
              ? `<a href="${esc(safeUrl(source.url))}" target="_blank" rel="noopener noreferrer">Documentation <svg class="icon" aria-hidden="true"><use href="#i-external"></use></svg></a>`
              : ""
          }
        </div>`
    )
    .join("");

  body.innerHTML = `
    ${sections}
    <section class="about-section">
      <h3>Supported input formats</h3>
      <p>
        One variant per line. rsIDs (<code>rs113993960</code>), HGVS
        (<code>NM_000492.3:c.1521_1523del</code> or <code>NC_000007.14:g.117559592_117559594del</code>),
        SPDI (<code>NC_000017.11:7675087:C:T</code>) and VCF-style lines
        (<code>7 117559591 rs113993960 TCTT T</code>). Comments start with <code>#</code>.
      </p>
    </section>
    <section class="about-section">
      <h3>Assembly safety</h3>
      <p>
        The assembly toggle selects both the Ensembl host and the coordinate interpretation. SPDI and
        genomic HGVS inputs that name a chromosome accession are rejected when the accession belongs to
        the other assembly, so GRCh37 coordinates cannot be silently annotated as GRCh38.
      </p>
    </section>
    <section class="about-section">
      <h3>Rate limits and caching</h3>
      <p>
        Requests are throttled and retried with exponential backoff on HTTP 429 or 5xx responses.
        Successful annotations are cached in memory for a few hours; ClinVar has the shortest cache.
        Nothing is written to disk and no input is retained after the response.
      </p>
    </section>
    <section class="about-section">
      <h3>Data sources</h3>
      <div class="about-sources">${sources}</div>
    </section>
    <section class="about-section">
      <h3>Privacy</h3>
      <p>${esc(meta.privacy_note || FALLBACK_META.privacy_note)}</p>
    </section>
    <div class="about-disclaimer">${esc(meta.disclaimer || FALLBACK_META.disclaimer)}</div>
    <div class="about-meta">
      <span class="meta-chip">v${esc(meta.app_version || "1.0.0")}</span>
      <span class="meta-chip">methodology ${esc(meta.methodology_version || "2026.1")}</span>
      <span class="meta-chip">max ${esc(meta.max_variants || 200)} variants</span>
      <span class="meta-chip">Ensembl REST + NCBI ClinVar</span>
    </div>`;
}

/* --------------------------------------------------------------------------
   Exports
   -------------------------------------------------------------------------- */

function exportCsv() {
  const result = state.result;
  if (!result) return;
  downloadFile(
    `variant-triage_${result.meta.assembly}_${fileStamp()}.csv`,
    `\ufeff${buildCsv(result)}`,
    "text/csv;charset=utf-8"
  );
  showToast("CSV export downloaded with assembly, host, timestamp and disclaimer.", "success");
}

function exportJson() {
  const result = state.result;
  if (!result) return;
  downloadFile(
    `variant-triage_${result.meta.assembly}_${fileStamp()}.json`,
    buildJson(result),
    "application/json;charset=utf-8"
  );
  showToast("JSON export downloaded with assembly, host, timestamp and disclaimer.", "success");
}

function exportMarkdown() {
  const result = state.result;
  if (!result) return;
  downloadFile(
    `variant-triage_${result.meta.assembly}_${fileStamp()}.md`,
    buildMarkdown(result),
    "text/markdown;charset=utf-8"
  );
  showToast("Markdown export downloaded with assembly, host, timestamp and disclaimer.", "success");
}

function downloadFile(filename, content, mime) {
  const blob = new Blob([content], { type: mime });
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement("a");
  anchor.href = url;
  anchor.download = filename;
  document.body.appendChild(anchor);
  anchor.click();
  anchor.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1500);
}

/* --------------------------------------------------------------------------
   Toast
   -------------------------------------------------------------------------- */

let toastTimer = null;

function showToast(message, type = "info") {
  const toast = $("#toast");
  if (!toast) return;
  toast.textContent = message;
  toast.className = `toast show toast-${type}`;
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => {
    toast.className = "toast";
  }, 4200);
}
