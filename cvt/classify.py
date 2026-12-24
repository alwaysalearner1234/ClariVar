"""ClinVar classification, allele-rarity labels and VUS evidence-gap generation."""

from __future__ import annotations

import re
from typing import Any

REVIEW_RANK = {
    "practice guideline": 5,
    "reviewed by expert panel": 4,
    "criteria provided, multiple submitters, no conflicts": 3,
    "criteria provided, single submitter": 2,
    "criteria provided, conflicting classifications": 1,
    "no assertion criteria provided": 0,
    "no assertion provided": 0,
}

CATEGORY_SEVERITY = {
    "pathogenic": 6,
    "likely_pathogenic": 5,
    "vus": 4,
    "conflicting": 3,
    "likely_benign": 2,
    "benign": 1,
    "other": 0,
    "not_provided": -1,
    "unknown": -2,
}

BADGES = {
    "pathogenic": ("PATHOGENIC", "pathogenic"),
    "likely_pathogenic": ("LIKELY PATHOGENIC", "pathogenic"),
    "vus": ("VUS", "vus"),
    "conflicting": ("CONFLICTING", "vus"),
    "benign": ("BENIGN", "benign"),
    "likely_benign": ("LIKELY BENIGN", "benign"),
    "other": ("OTHER", "other"),
    "not_provided": ("NOT CLASSIFIED", "other"),
    "unknown": ("NO CLINVAR", "unknown"),
}

REVIEW_LABELS = {
    "practice guideline": "Practice guideline",
    "reviewed by expert panel": "Reviewed by expert panel",
    "criteria provided, multiple submitters, no conflicts": "Multiple submitters, no conflicts",
    "criteria provided, single submitter": "Single submitter",
    "criteria provided, conflicting classifications": "Conflicting classifications",
    "no assertion criteria provided": "No assertion criteria provided",
    "no assertion provided": "No assertion provided",
}


def review_rank(status: str | None) -> int:
    return REVIEW_RANK.get((status or "").strip().lower(), -1)


def normalize_category(text: str | None) -> str:
    raw = str(text or "").strip().lower()
    if not raw:
        return "unknown"
    compact = re.sub(r"[^a-z]+", "", raw)
    if "conflicting" in compact:
        return "conflicting"
    if "uncertain" in compact or compact == "vus":
        return "vus"
    if "pathogenic" in compact:
        if "pathogeniclikelypathogenic" in compact or "likelypathogenicpathogenic" in compact:
            return "pathogenic"
        if "likelypathogenic" in compact:
            return "likely_pathogenic"
        return "pathogenic"
    if "benign" in compact:
        return "likely_benign" if "likelybenign" in compact else "benign"
    if compact in {"notprovided", "noclinvarrecord", "noclassificationprovided"}:
        return "not_provided"
    if compact in {
        "drugresponse",
        "riskfactor",
        "association",
        "protective",
        "affects",
        "other",
        "noeffect",
        "establishedriskallele",
        "likelyriskallele",
    }:
        return "other"
    return "unknown"


def _badge(category: str, detail: str | None = None) -> tuple[str, str, str]:
    text, bucket = BADGES.get(category, BADGES["unknown"])
    return text, bucket, category


def _format_significance(values: list[str]) -> str:
    seen = []
    for value in values:
        cleaned = " ".join(str(value or "").replace("_", " ").split())
        if cleaned and cleaned.lower() not in {v.lower() for v in seen}:
            seen.append(cleaned)
    return " · ".join(seen)


def _sort_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return sorted(
        records,
        key=lambda record: (
            review_rank(record.get("review_status")),
            CATEGORY_SEVERITY.get(record.get("category", "unknown"), -2),
            record.get("last_evaluated") or "",
        ),
        reverse=True,
    )


def classify_variant(
    clinvar_records: list[dict[str, Any]],
    ensembl_significance: list[str] | None,
    clinvar_error: str | None = None,
) -> dict[str, Any]:
    """Combine ClinVar records and Ensembl's ClinVar-derived strings into a badge."""
    records = []
    for record in clinvar_records or []:
        enriched = dict(record)
        enriched["category"] = normalize_category(record.get("classification"))
        enriched["review_rank"] = review_rank(record.get("review_status"))
        enriched["review_label"] = REVIEW_LABELS.get(
            (record.get("review_status") or "").lower(),
            record.get("review_status") or "Review status not provided",
        )
        records.append(enriched)
    records = _sort_records(records)

    notes: list[str] = []

    if records:
        authoritative = records[0]
        category = authoritative["category"]
        categories = {record["category"] for record in records}
        if len(categories) > 1:
            distinct = _format_significance([r["classification"] for r in records])
            notes.append(
                f"ClinVar holds {len(categories)} different interpretation types ({distinct}). "
                "The badge follows the record with the strongest review status."
            )
        accessions = [r.get("accession") for r in records if r.get("accession")]
        conditions = []
        for record in records:
            for condition in record.get("conditions") or []:
                if condition not in conditions:
                    conditions.append(condition)
        badge, bucket, label_key = _badge(category, authoritative.get("classification"))
        return {
            "badge": badge,
            "bucket": bucket,
            "category": label_key,
            "significance_summary": _format_significance(
                [r["classification"] for r in records]
            ),
            "review_status": authoritative.get("review_status") or "",
            "review_label": authoritative.get("review_label") or "Review status not provided",
            "review_rank": authoritative.get("review_rank", -1),
            "last_evaluated": authoritative.get("last_evaluated") or "",
            "conditions": conditions,
            "accessions": accessions,
            "records": records,
            "source": "ClinVar (NCBI E-utilities)",
            "notes": notes,
            "is_vus": bucket == "vus",
        }

    if ensembl_significance:
        categories = [normalize_category(value) for value in ensembl_significance]
        categories = [category for category in categories if category != "unknown"]
        if categories:
            category = max(categories, key=lambda c: CATEGORY_SEVERITY.get(c, -2))
            badge, bucket, label_key = _badge(category, ensembl_significance[0])
            notes.append(
                "ClinVar E-utilities did not return a record for this variant. The badge is derived "
                "from Ensembl's ClinVar annotations and carries no review status."
            )
            return {
                "badge": badge,
                "bucket": bucket,
                "category": label_key,
                "significance_summary": _format_significance(ensembl_significance),
                "review_status": "",
                "review_label": "Review status unavailable",
                "review_rank": -1,
                "last_evaluated": "",
                "conditions": [],
                "accessions": [],
                "records": [],
                "source": "Ensembl (ClinVar-derived)",
                "notes": notes,
                "is_vus": bucket == "vus",
            }

    badge, bucket, label_key = _badge("unknown")
    if clinvar_error:
        notes.append(f"ClinVar lookup failed: {clinvar_error}")
    else:
        notes.append(
            "No ClinVar classification was found for this variant. Absence of a ClinVar record is "
            "not evidence that the variant is benign."
        )
    return {
        "badge": badge,
        "bucket": bucket,
        "category": label_key,
        "significance_summary": "No ClinVar classification",
        "review_status": "",
        "review_label": "No ClinVar record",
        "review_rank": -1,
        "last_evaluated": "",
        "conditions": [],
        "accessions": [],
        "records": [],
        "source": "None",
        "notes": notes,
        "is_vus": False,
    }


def _as_float(value: Any) -> float | None:
    try:
        if value is None or value == "":
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_frequency(vep_result: dict[str, Any], alt: str | None) -> dict[str, Any]:
    gnomad_genome = None
    gnomad_exome = None
    thousand_genomes = None
    source = None

    for coloc in vep_result.get("colocated_variants") or []:
        frequencies = coloc.get("frequencies") or {}
        if not isinstance(frequencies, dict) or not frequencies:
            continue
        keys = []
        if alt and alt in frequencies:
            keys = [alt]
        elif "-" in frequencies:
            keys = ["-"]
        else:
            keys = list(frequencies.keys())[:1]
        for key in keys:
            payload = frequencies.get(key) or {}
            if not isinstance(payload, dict):
                continue
            gnomad_genome = gnomad_genome or _as_float(payload.get("gnomadg"))
            gnomad_exome = gnomad_exome or _as_float(payload.get("gnomade"))
            thousand_genomes = thousand_genomes or _as_float(payload.get("af"))
            source = source or "Ensembl VEP colocated_variants"
        if gnomad_genome is not None or gnomad_exome is not None:
            break

    primary = gnomad_genome if gnomad_genome is not None else gnomad_exome
    if primary is None:
        primary = thousand_genomes

    return {
        "gnomad_genome": gnomad_genome,
        "gnomad_exome": gnomad_exome,
        "thousand_genomes": thousand_genomes,
        "ensembl_maf": None,
        "primary": primary,
        "rarity": rarity_label(primary),
        "source": source,
    }


def rarity_label(af: float | None) -> str:
    if af is None:
        return "unknown"
    if af == 0:
        return "absent from gnomAD"
    if af < 0.0001:
        return "ultra-rare"
    if af < 0.01:
        return "rare"
    if af < 0.05:
        return "low frequency"
    return "common"


def apply_ensembl_maf(frequency: dict[str, Any], maf: Any) -> dict[str, Any]:
    value = _as_float(maf)
    if value is None:
        return frequency
    updated = dict(frequency)
    updated["ensembl_maf"] = value
    if updated.get("primary") is None:
        updated["primary"] = value
        updated["rarity"] = rarity_label(value)
        updated["source"] = "Ensembl Variation MAF"
    return updated


def _fmt_percent(value: float | None) -> str:
    if value is None:
        return "not available"
    if value == 0:
        return "0% (absent)"
    percent = value * 100
    if percent < 0.01:
        return f"{percent:.4f}%"
    if percent < 1:
        return f"{percent:.3f}%"
    return f"{percent:.2f}%"


def build_evidence_gaps(variant: dict[str, Any]) -> dict[str, Any]:
    frequency = variant.get("frequency") or {}
    af = frequency.get("primary")
    rarity = frequency.get("rarity") or "unknown"
    items: list[dict[str, str]] = []

    if af is None:
        items.append(
            {
                "key": "population_frequency",
                "label": "Population frequency",
                "status": "missing",
                "detail": (
                    "No gnomAD allele frequency was returned for this variant. Query gnomAD v4 "
                    "directly. Absence from a population database is not proof of pathogenicity."
                ),
            }
        )
    else:
        items.append(
            {
                "key": "population_frequency",
                "label": "Population frequency",
                "status": "available",
                "detail": (
                    f"gnomAD AF {_fmt_percent(af)} ({rarity}). Rarity is context, not proof: rare "
                    "variants can be benign, and common variants can still act as risk factors."
                ),
            }
        )

    items.append(
        {
            "key": "conservation",
            "label": "Conservation / constraint",
            "status": "not_assessed",
            "detail": (
                "Not assessed here. Check phyloP/GERP at the nucleotide position and gene-level "
                "constraint (pLI, LOEUF, missense Z). Conservation supports function, not causality."
            ),
        }
    )
    items.append(
        {
            "key": "segregation",
            "label": "Family segregation",
            "status": "not_assessed",
            "detail": (
                "Not assessed. Requires de novo observations or co-segregation with disease in a "
                "family; this app has no pedigree or phenotype data."
            ),
        }
    )
    items.append(
        {
            "key": "functional",
            "label": "Functional assays",
            "status": "not_assessed",
            "detail": (
                "Not assessed. No experimental evidence (splicing, enzyme activity, cell or organoid "
                "assays) is included in this result."
            ),
        }
    )

    clinvar = variant.get("clinvar") or {}
    review = clinvar.get("review_status")
    if review:
        items.append(
            {
                "key": "clinvar_review",
                "label": "ClinVar review status",
                "status": "available",
                "detail": (
                    f"{clinvar.get('review_label') or review}. Review status describes how much "
                    "curation a submission received, not whether the classification is correct."
                ),
            }
        )
    else:
        items.append(
            {
                "key": "clinvar_review",
                "label": "ClinVar review status",
                "status": "missing",
                "detail": (
                    "No ClinVar review status is available. Without a reviewed record, the "
                    "interpretation rests on unreviewed or absent submissions."
                ),
            }
        )

    canonical = variant.get("canonical_transcript_data") or {}
    sift = canonical.get("sift_prediction")
    polyphen = canonical.get("polyphen_prediction")
    if sift or polyphen:
        predictors = []
        if sift:
            score = canonical.get("sift_score")
            predictors.append(f"SIFT {sift}" + (f" ({score})" if score is not None else ""))
        if polyphen:
            score = canonical.get("polyphen_score")
            predictors.append(
                f"PolyPhen-2 {polyphen}" + (f" ({score})" if score is not None else "")
            )
        items.append(
            {
                "key": "in_silico",
                "label": "In silico predictors",
                "status": "available",
                "detail": (
                    "; ".join(predictors)
                    + ". Computational predictors are hypotheses; they do not replace functional or "
                    "segregation evidence and can disagree."
                ),
            }
        )
    else:
        items.append(
            {
                "key": "in_silico",
                "label": "In silico predictors",
                "status": "missing",
                "detail": (
                    "No SIFT or PolyPhen-2 prediction is available for the canonical transcript. "
                    "Other tools (REVEL, SpliceAI, CADD) were not run."
                ),
            }
        )

    items.append(
        {
            "key": "acmg",
            "label": "ACMG/AMP classification",
            "status": "not_assessed",
            "detail": (
                "No ACMG/AMP criteria were applied and no clinical classification is produced. "
                "A formal classification needs phenotype, inheritance, frequency thresholds, "
                "segregation, functional data and curator review."
            ),
        }
    )

    missing = sum(1 for item in items if item["status"] != "available")
    return {
        "items": items,
        "missing_count": missing,
        "total": len(items),
        "headline": f"{missing} of {len(items)} evidence types are missing or not assessed.",
    }


def summarize(variants: list[dict[str, Any]]) -> dict[str, int]:
    summary = {
        "total": len(variants),
        "pathogenic": 0,
        "vus": 0,
        "benign": 0,
        "other": 0,
        "unknown": 0,
    }
    for variant in variants:
        bucket = (variant.get("clinvar") or {}).get("bucket", "unknown")
        if bucket not in summary:
            bucket = "unknown"
        summary[bucket] += 1
    return summary
