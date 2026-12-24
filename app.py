"""Flask entry point for the Clinical Variant Triage & VUS Explorer."""

from __future__ import annotations

import logging
import os
import uuid

from flask import Flask, jsonify, request, send_from_directory

from cvt.config import (
    APP_NAME,
    APP_VERSION,
    ASSEMBLIES,
    DATA_SOURCES,
    DEFAULT_ASSEMBLY,
    DISCLAIMER,
    MAX_VARIANTS,
    METHODOLOGY_VERSION,
    PRIVACY_NOTE,
)
from cvt.net import UpstreamError
from cvt.parser import InputError
from cvt.triage import run_triage

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(name)s: %(message)s",
)
log = logging.getLogger("cvt")

app = Flask(__name__, static_folder="static", static_url_path="/static")
app.config["MAX_CONTENT_LENGTH"] = 2 * 1024 * 1024
app.json.ensure_ascii = False
app.json.sort_keys = False

PRESETS = [
    {
        "id": "mixed",
        "label": "Mixed triage demo",
        "description": "Pathogenic CFTR, VUS BRCA2, drug-response MTHFR, pathogenic TP53",
        "variants": ["rs113993960", "rs397508023", "rs1801133", "rs28934578"],
    },
    {
        "id": "vus",
        "label": "VUS examples",
        "description": "Four uncertain or conflicting interpretations across BRCA2, BRCA1, MUTYH and HBB",
        "variants": ["rs397508023", "rs80357096", "rs876660199", "rs63750717"],
    },
    {
        "id": "formats",
        "label": "HGVS / VCF / SPDI demo",
        "description": "One variant in each supported input format, including a GRCh38 SPDI",
        "variants": [
            "NM_007294.4:c.68_69del",
            "7 117559591 rs113993960 TCTT T",
            "NC_000017.11:7675087:C:T",
            "rs1801133",
        ],
    },
]

ABOUT_SECTIONS = [
    {
        "title": "What this tool does",
        "body": (
            "It resolves each input to a genomic position with the Ensembl Variant Recoder and VEP, "
            "lists every transcript consequence, and restates the ClinVar germline classification "
            "with its review status. It then groups variants into pathogenic/likely pathogenic, "
            "uncertain (VUS or conflicting), benign/likely benign, and other categories."
        ),
    },
    {
        "title": "What this tool does not do",
        "body": (
            "It does not perform ACMG/AMP classification, phenotype matching, segregation analysis, "
            "functional interpretation, or clinical decision support. It does not decide whether a "
            "variant causes disease, and it does not convert coordinates between assemblies."
        ),
    },
    {
        "title": "How the badge is chosen",
        "body": (
            "ClinVar records are retrieved from NCBI E-utilities. The badge follows the record with the "
            "strongest review status (practice guideline > expert panel > multiple submitters, no "
            "conflicts > single submitter > conflicting > no assertion). If ClinVar is unavailable, the "
            "badge falls back to Ensembl's ClinVar-derived significance strings and is marked as having "
            "no review status. 'Conflicting' and non-P/B categories such as drug response are shown "
            "explicitly instead of being forced into a VUS or benign bucket."
        ),
    },
    {
        "title": "Assembly handling",
        "body": (
            "GRCh38 and GRCh37 use different Ensembl hosts. SPDI and genomic HGVS inputs that name a "
            "RefSeq chromosome accession are checked against the selected assembly before any request, "
            "so GRCh37 coordinates cannot be silently interpreted as GRCh38. rsIDs are resolved "
            "independently on each assembly."
        ),
    },
    {
        "title": "Why consequence and rarity are not pathogenicity",
        "body": (
            "A VEP term such as missense_variant, splice_region_variant or inframe_deletion describes a "
            "predicted effect on a transcript, not a clinical outcome. Allele rarity describes how often "
            "a variant is observed, not whether it damages a gene. Both are inputs to curation, never "
            "conclusions."
        ),
    },
    {
        "title": "Known limitations",
        "body": (
            "Ensembl and ClinVar may be unavailable or rate-limited. ClinVar records can be outdated or "
            "describe a different allele of the same rsID. Transcript sets, canonical choices and MANE "
            "Select change between releases. In-memory caches can serve data up to a few hours old. "
            "Always verify against the current ClinVar, gnomAD and primary literature."
        ),
    },
]


@app.get("/")
def index():
    return send_from_directory(app.static_folder, "index.html")


@app.get("/api/health")
def health():
    return jsonify(
        {
            "status": "ok",
            "app": APP_NAME,
            "version": APP_VERSION,
            "methodology_version": METHODOLOGY_VERSION,
            "default_assembly": DEFAULT_ASSEMBLY,
        }
    )


@app.get("/api/meta")
def meta():
    return jsonify(
        {
            "app_name": APP_NAME,
            "app_version": APP_VERSION,
            "methodology_version": METHODOLOGY_VERSION,
            "default_assembly": DEFAULT_ASSEMBLY,
            "assemblies": [
                {
                    "id": key,
                    "label": value["label"],
                    "description": value["description"],
                    "host": value["host"],
                }
                for key, value in ASSEMBLIES.items()
            ],
            "max_variants": MAX_VARIANTS,
            "presets": PRESETS,
            "disclaimer": DISCLAIMER,
            "privacy_note": PRIVACY_NOTE,
            "data_sources": DATA_SOURCES,
            "about_sections": ABOUT_SECTIONS,
        }
    )


@app.post("/api/triage")
def triage():
    payload = request.get_json(silent=True)
    if not isinstance(payload, dict):
        return jsonify({"error": "Send a JSON body with 'assembly' and 'input'."}), 400

    assembly = payload.get("assembly") or DEFAULT_ASSEMBLY
    if assembly not in ASSEMBLIES:
        return (
            jsonify({"error": f"Unsupported assembly '{assembly}'. Choose GRCh38 or GRCh37."}),
            400,
        )

    text = payload.get("input")
    if text is None and isinstance(payload.get("variants"), list):
        text = "\n".join(str(item) for item in payload["variants"])
    if not isinstance(text, str):
        return jsonify({"error": "The 'input' field must be a string."}), 400

    request_id = uuid.uuid4().hex[:12]
    try:
        result = run_triage(assembly, text)
    except InputError as exc:
        return jsonify({"error": str(exc)}), 400
    except UpstreamError as exc:
        log.warning("[%s] upstream failure: %s", request_id, exc)
        return (
            jsonify(
                {
                    "error": str(exc),
                    "detail": (
                        "No results were produced because an annotation service could not be reached. "
                        "Check your connection and retry."
                    ),
                    "request_id": request_id,
                }
            ),
            502,
        )
    except Exception:
        log.exception("[%s] unexpected triage failure", request_id)
        return (
            jsonify(
                {
                    "error": "Unexpected server error while annotating variants.",
                    "request_id": request_id,
                }
            ),
            500,
        )

    result["meta"]["request_id"] = request_id
    log.info(
        "[%s] triaged %d variants on %s in %d ms",
        request_id,
        result["meta"]["analyzed_count"],
        assembly,
        result["meta"]["elapsed_ms"],
    )
    return jsonify(result)


@app.errorhandler(413)
def too_large(_error):
    return jsonify({"error": "Request body is too large. Submit at most 200 variants."}), 413


@app.after_request
def security_headers(response):
    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["X-Frame-Options"] = "DENY"
    response.headers["Referrer-Policy"] = "no-referrer"
    response.headers["Permissions-Policy"] = "geolocation=(), camera=(), microphone=()"
    response.headers["Content-Security-Policy"] = (
        "default-src 'self'; "
        "script-src 'self'; "
        "style-src 'self' 'unsafe-inline'; "
        "img-src 'self' data:; "
        "connect-src 'self'; "
        "font-src 'self'; "
        "frame-ancestors 'none'; "
        "base-uri 'none'; "
        "form-action 'self'"
    )
    if request.path.startswith("/api/"):
        response.headers["Cache-Control"] = "no-store"
    return response


if __name__ == "__main__":
    port = int(os.environ.get("PORT", "12000"))
    app.run(host="0.0.0.0", port=port, threaded=True, debug=False)
