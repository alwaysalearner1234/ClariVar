"""Orchestrates parsing, Ensembl VEP, ClinVar and classification into a response."""

from __future__ import annotations

import logging
import time
from datetime import datetime, timezone
from typing import Any

from . import classify
from .cache import cache_stats
from .clinvar import ClinVarClient
from .config import (
    APP_VERSION,
    ASSEMBLIES,
    CHROM_ACCESSION,
    DISCLAIMER,
    METHODOLOGY_VERSION,
    PRIVACY_NOTE,
)
from .ensembl import EnsemblClient
from .net import UpstreamError
from .parser import ParseResult, ParsedInput, parse_inputs

log = logging.getLogger(__name__)

IMPACT_RANK = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}
VEP_KIND = {"rsid": "rsid", "hgvs": "hgvs", "spdi": "region", "vcf": "region"}


def _lookup_result(results: dict[str, dict], value: str) -> dict | None:
    if value in results:
        return results[value]
    lowered = value.lower()
    for key, result in results.items():
        if key.lower() == lowered:
            return result
    stripped = "".join(value.split())
    for key, result in results.items():
        if "".join(key.split()).lower() == stripped.lower():
            return result
    return None


def _alleles(result: dict, parsed: ParsedInput) -> tuple[str | None, str | None, list[str]]:
    ref = parsed.ref
    alt = parsed.alt
    allele_string = result.get("allele_string") or ""
    parts = [part for part in str(allele_string).split("/") if part]
    if not ref and parts:
        ref = parts[0]
    if alt is None and len(parts) == 2:
        alt = parts[1]
    alts = parts[1:] if len(parts) > 1 else ([alt] if alt else [])
    return ref, alt, alts


def _is_multi_allelic(ref: str | None, alts: list[str]) -> bool:
    """True when several ALT alleles are the same length as REF (true multi-allelic site).

    Indel representations often add a redundant repeat allele (for example
    ``TCTT/T/TCTTCTT``); those are not treated as multi-allelic to avoid noise.
    """
    if not ref or len(alts) < 2:
        return False
    return len([alt for alt in alts if len(alt) == len(ref)]) > 1


def _candidate_rsid(result: dict) -> str | None:
    direct = str(result.get("input") or "")
    if direct.lower().startswith("rs"):
        return direct.lower()
    for coloc in result.get("colocated_variants") or []:
        identifier = str(coloc.get("id") or "")
        if identifier.lower().startswith("rs"):
            return identifier.lower()
    return None


def _spdi_string(assembly: str, chrom: str | None, pos: int | None, ref: str | None, alt: str | None) -> str | None:
    if not chrom or not pos or not ref or not alt:
        return None
    accession = CHROM_ACCESSION[assembly].get(chrom)
    if not accession:
        return None
    if not ref.replace("N", "A").isalpha() or not alt.replace("-", "A").replace("N", "A").isalpha():
        return None
    inserted = "" if alt == "-" else alt
    return f"{accession}:{pos - 1}:{ref}:{inserted}"


def _sort_transcripts(transcripts: list[dict]) -> list[dict]:
    def key(tx: dict):
        return (
            0 if tx.get("is_canonical") else 1,
            -IMPACT_RANK.get((tx.get("impact") or "").upper(), 0),
            0 if tx.get("biotype") == "protein_coding" else 1,
            tx.get("transcript_id") or "",
        )

    return sorted(transcripts, key=key)


def _build_transcripts(
    raw_transcripts: list[dict], gene_lookup: dict[str, dict]
) -> list[dict]:
    transcripts: list[dict] = []
    seen: set[tuple] = set()
    for raw in raw_transcripts:
        transcript_id = raw.get("transcript_id")
        if not transcript_id:
            continue
        signature = (
            transcript_id,
            tuple(raw.get("consequence_terms") or []),
            raw.get("hgvsc"),
            raw.get("variant_allele"),
        )
        if signature in seen:
            continue
        seen.add(signature)

        gene_info = gene_lookup.get(raw.get("gene_id") or "") or {}
        gene_transcripts = gene_info.get("transcripts") or {}
        canonical_id = gene_info.get("canonical")
        is_canonical = bool(raw.get("canonical")) or (
            canonical_id is not None and transcript_id == canonical_id
        )
        biotype = raw.get("biotype") or (gene_transcripts.get(transcript_id) or {}).get("biotype")

        transcripts.append(
            {
                "transcript_id": transcript_id,
                "gene_id": raw.get("gene_id"),
                "gene_symbol": raw.get("gene_symbol") or gene_info.get("gene_symbol"),
                "biotype": biotype or "unknown",
                "is_canonical": is_canonical,
                "consequence_terms": list(raw.get("consequence_terms") or []),
                "impact": raw.get("impact") or "MODIFIER",
                "hgvsc": raw.get("hgvsc"),
                "hgvsp": raw.get("hgvsp"),
                "sift_prediction": raw.get("sift_prediction"),
                "sift_score": raw.get("sift_score"),
                "polyphen_prediction": raw.get("polyphen_prediction"),
                "polyphen_score": raw.get("polyphen_score"),
                "amino_acids": raw.get("amino_acids"),
                "codons": raw.get("codons"),
                "protein_start": raw.get("protein_start"),
                "protein_end": raw.get("protein_end"),
                "cdna_start": raw.get("cdna_start"),
                "cdna_end": raw.get("cdna_end"),
                "cds_start": raw.get("cds_start"),
                "cds_end": raw.get("cds_end"),
                "exon": raw.get("exon"),
                "intron": raw.get("intron"),
                "strand": raw.get("strand"),
                "variant_allele": raw.get("variant_allele"),
                "flags": raw.get("flags") or [],
                "tsl": raw.get("tsl"),
                "source": raw.get("source"),
                "distance": raw.get("distance"),
                "mane_select": raw.get("mane_select"),
                "mane_plus_clinical": raw.get("mane_plus_clinical"),
            }
        )
    return _sort_transcripts(transcripts)


def _choose_heuristic_canonical(transcripts: list[dict]) -> dict | None:
    if not transcripts:
        return None
    protein_coding = [tx for tx in transcripts if tx.get("biotype") == "protein_coding"]
    pool = protein_coding or transcripts

    def span(tx: dict) -> int:
        try:
            return int(tx.get("cds_end") or 0) - int(tx.get("cds_start") or 0)
        except (TypeError, ValueError):
            return 0

    return max(pool, key=span)


def _links(assembly: str, rsid: str, chrom: str | None, pos: int | None, ref: str | None, alt: str | None, accessions: list[str]) -> dict[str, str]:
    links: dict[str, str] = {}
    if rsid:
        domain = "grch37.ensembl.org" if assembly == "GRCh37" else "www.ensembl.org"
        links["ensembl"] = f"https://{domain}/Homo_sapiens/Variation/Explore?v={rsid}"
    elif chrom and pos:
        domain = "grch37.ensembl.org" if assembly == "GRCh37" else "www.ensembl.org"
        links["ensembl"] = (
            f"https://{domain}/Homo_sapiens/Location/View?r={chrom}:{max(pos - 25, 1)}-{pos + 25}"
        )
    for accession in accessions:
        digits = "".join(ch for ch in str(accession) if ch.isdigit())
        if digits:
            links["clinvar"] = f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{int(digits)}/"
            break
    if chrom and pos and ref and alt and len(ref) == 1 and len(alt) == 1:
        dataset = "gnomad_r2_1" if assembly == "GRCh37" else "gnomad_r4"
        links["gnomad"] = (
            f"https://gnomad.broadinstitute.org/variant/{chrom}-{pos}-{ref}-{alt}?dataset={dataset}"
        )
    return links


def _flags_for(
    assembly: str,
    result: dict,
    transcripts: list[dict],
    alts: list[str],
    canonical_source: str,
    clinvar: dict,
) -> list[dict]:
    flags: list[dict] = []
    returned_assembly = result.get("assembly_name")
    if returned_assembly and returned_assembly != assembly:
        flags.append(
            {
                "code": "assembly_mismatch",
                "severity": "error",
                "message": (
                    f"Ensembl returned coordinates on {returned_assembly}, but {assembly} is selected. "
                    "Do not interpret this result."
                ),
            }
        )
    if not transcripts:
        if result.get("intergenic_consequences"):
            flags.append(
                {
                    "code": "intergenic",
                    "severity": "warning",
                    "message": (
                        f"No transcript overlaps this position in {assembly}. If you expected a coding "
                        "effect, verify the reference assembly and coordinates."
                    ),
                }
            )
        else:
            flags.append(
                {
                    "code": "no_transcripts",
                    "severity": "warning",
                    "message": (
                        "Ensembl VEP returned no transcript consequences. This can indicate an assembly "
                        "mismatch (coordinates from the other reference) or an unsupported position."
                    ),
                }
            )
    if _is_multi_allelic(result.get("allele_string", "").split("/")[0], alts):
        flags.append(
            {
                "code": "multi_allelic",
                "severity": "info",
                "message": (
                    f"This rsID is multi-allelic ({', '.join(alts)}). ClinVar may hold different "
                    "interpretations for different alleles; inspect the ClinVar records."
                ),
            }
        )
    if canonical_source == "heuristic":
        flags.append(
            {
                "code": "canonical_heuristic",
                "severity": "info",
                "message": (
                    "Canonical transcript metadata could not be retrieved; the longest protein-coding "
                    "transcript is highlighted as a fallback."
                ),
            }
        )
    if canonical_source == "ensembl_not_in_results":
        flags.append(
            {
                "code": "canonical_not_in_results",
                "severity": "info",
                "message": (
                    "The Ensembl canonical transcript has no consequence for this variant; other "
                    "transcripts are shown in the drawer."
                ),
            }
        )
    if canonical_source == "not_returned":
        flags.append(
            {
                "code": "canonical_not_returned",
                "severity": "info",
                "message": (
                    "No canonical transcript consequence was returned for this variant. All returned "
                    "transcripts are listed; do not assume any one of them is canonical."
                ),
            }
        )
    if clinvar.get("bucket") == "unknown":
        flags.append(
            {
                "code": "clinvar_missing",
                "severity": "info",
                "message": "No ClinVar classification is available; treat the interpretation as unknown.",
            }
        )
    return flags


def _base_variant(
    index: int, assembly: str, parsed: ParsedInput, result: dict
) -> dict[str, Any]:
    ref, alt, alts = _alleles(result, parsed)
    return {
        "key": f"v{index}",
        "input": parsed.raw,
        "resolved_query": parsed.api_value,
        "input_kind": parsed.kind,
        "rsid": parsed.api_value.lower() if parsed.kind == "rsid" else "",
        "assembly": assembly,
        "chrom": result.get("seq_region_name"),
        "pos": result.get("start"),
        "end": result.get("end"),
        "strand": result.get("strand"),
        "ref": ref,
        "alt": alt,
        "alts": alts,
        "allele_string": result.get("allele_string"),
        "most_severe_consequence": result.get("most_severe_consequence") or "unknown",
        "consequence_terms": sorted(
            {
                term
                for tx in result.get("transcript_consequences") or []
                for term in tx.get("consequence_terms") or []
            }
        ),
        "gene_symbols": [],
        "primary_gene": "",
        "impact": "",
        "transcripts": [],
        "transcript_count": 0,
        "canonical_transcript": None,
        "canonical_biotype": None,
        "canonical_transcript_data": None,
        "canonical_source": "none",
        "hgvsg": None,
        "spdi": None,
    }


def run_triage(assembly: str, text: str) -> dict[str, Any]:
    started = time.monotonic()
    parsed: ParseResult = parse_inputs(text, assembly)
    client = EnsemblClient(assembly)
    clinvar_client = ClinVarClient()

    errors: list[dict[str, str]] = [
        {
            "input": item.raw,
            "kind": item.kind,
            "message": item.error or "Invalid input.",
        }
        for item in parsed.rejected
    ]

    by_kind: dict[str, list[ParsedInput]] = {}
    for item in parsed.items:
        by_kind.setdefault(VEP_KIND[item.kind], []).append(item)

    vep_results: dict[str, dict] = {}
    vep_errors: dict[str, str] = {}
    for kind, items in by_kind.items():
        try:
            results, failures = client.vep_batch(kind, [item.api_value for item in items])
        except UpstreamError as exc:
            results, failures = {}, {item.api_value: str(exc) for item in items}
        vep_results.update(results)
        vep_errors.update(failures)

    variants: list[dict[str, Any]] = []
    for index, item in enumerate(parsed.items):
        result = _lookup_result(vep_results, item.api_value)
        if result is None:
            errors.append(
                {
                    "input": item.raw,
                    "kind": item.kind,
                    "message": vep_errors.get(item.api_value)
                    or "Ensembl VEP did not return an annotation for this variant.",
                }
            )
            continue
        variants.append(_base_variant(index, assembly, item, result))

    # rsIDs that were not supplied directly are recovered from VEP colocated
    # variants, then from the Variant Recoder using the resolved SPDI.
    spdi_map: dict[str, dict] = {}
    spdi_queries = []
    for variant in variants:
        if variant["rsid"]:
            continue
        result = _lookup_result(vep_results, variant["resolved_query"]) or {}
        candidate = _candidate_rsid(result)
        if candidate:
            variant["rsid"] = candidate
            continue
        spdi = _spdi_string(assembly, variant["chrom"], variant["pos"], variant["ref"], variant["alt"])
        if spdi:
            spdi_map[spdi] = variant
            spdi_queries.append(spdi)
    if spdi_queries:
        recoder_results, _ = client.recoder_batch(spdi_queries)
        for spdi, record in recoder_results.items():
            variant = spdi_map.get(spdi)
            if not variant:
                continue
            variant["spdi"] = spdi
            rsids = [value.lower() for value in record.get("ids") or [] if str(value).lower().startswith("rs")]
            if rsids:
                variant["rsid"] = rsids[0]
            if record.get("hgvsg"):
                variant["hgvsg"] = record["hgvsg"][0]

    all_gene_ids = sorted(
        {
            tx.get("gene_id")
            for variant in variants
            for tx in (_lookup_result(vep_results, variant["resolved_query"]) or {}).get(
                "transcript_consequences"
            )
            or []
            if tx.get("gene_id")
        }
    )
    has_canonical_flags = any(
        tx.get("canonical")
        for result in vep_results.values()
        for tx in result.get("transcript_consequences") or []
    )
    # VEP returns canonical flags when asked, so the slow expand lookup is only
    # a fallback for servers that do not support the flag.
    gene_lookup = (
        client.canonical_transcripts(all_gene_ids)
        if all_gene_ids and not has_canonical_flags
        else {}
    )

    all_rsids = sorted({variant["rsid"] for variant in variants if variant["rsid"]})
    clinvar_results, clinvar_errors = clinvar_client.lookup(all_rsids) if all_rsids else ({}, {})
    # Ensembl Variation is only needed when ClinVar has no record for an rsID;
    # VEP already supplies gnomAD frequencies for known variants.
    needs_variation = [
        rsid for rsid in all_rsids if not (clinvar_results.get(rsid) or {}).get("records")
    ]
    variation = client.variation_batch(needs_variation) if needs_variation else {}

    clinvar_failed = len(clinvar_errors)
    clinvar_ok = len(all_rsids) - clinvar_failed

    for variant in variants:
        result = _lookup_result(vep_results, variant["resolved_query"]) or {}
        transcripts = _build_transcripts(
            result.get("transcript_consequences") or [], gene_lookup
        )
        variant["transcripts"] = transcripts
        variant["transcript_count"] = len(transcripts)
        variant["gene_symbols"] = list(
            dict.fromkeys(
                tx.get("gene_symbol") for tx in transcripts if tx.get("gene_symbol")
            )
        )
        variant["primary_gene"] = variant["gene_symbols"][0] if variant["gene_symbols"] else "Intergenic"
        variant["impact"] = max(
            (tx.get("impact") or "MODIFIER" for tx in transcripts),
            key=lambda value: IMPACT_RANK.get(value, 0),
            default="MODIFIER",
        )

        canonical_candidates = [tx for tx in transcripts if tx.get("is_canonical")]
        canonical_tx = None
        if canonical_candidates:
            canonical_tx = max(
                canonical_candidates,
                key=lambda tx: (
                    1 if tx.get("biotype") == "protein_coding" else 0,
                    IMPACT_RANK.get((tx.get("impact") or "").upper(), 0),
                ),
            )
        canonical_id = None
        if not canonical_candidates:
            for gene_id in dict.fromkeys(
                tx.get("gene_id") for tx in transcripts if tx.get("gene_id")
            ):
                info = gene_lookup.get(gene_id) or {}
                if info.get("canonical"):
                    canonical_id = info["canonical"]
                    break

        if canonical_tx:
            variant["canonical_transcript"] = canonical_tx["transcript_id"]
            variant["canonical_biotype"] = canonical_tx.get("biotype")
            variant["canonical_transcript_data"] = canonical_tx
            variant["canonical_source"] = "ensembl"
        elif canonical_id:
            variant["canonical_transcript"] = canonical_id
            gene_info = next(
                (info for info in gene_lookup.values() if info.get("canonical") == canonical_id),
                {},
            )
            variant["canonical_biotype"] = (
                (gene_info.get("transcripts") or {}).get(canonical_id) or {}
            ).get("biotype")
            variant["canonical_source"] = "ensembl_not_in_results"
        elif transcripts and not has_canonical_flags:
            fallback = _choose_heuristic_canonical(transcripts)
            if fallback:
                fallback["is_canonical"] = True
                variant["canonical_transcript"] = fallback["transcript_id"]
                variant["canonical_biotype"] = fallback.get("biotype")
                variant["canonical_transcript_data"] = fallback
                variant["canonical_source"] = "heuristic"
                variant["transcripts"] = _sort_transcripts(transcripts)
        elif transcripts:
            variant["canonical_source"] = "not_returned"

        rsid = variant["rsid"]
        variation_info = variation.get(rsid) or {}
        ensembl_sig = list(variation_info.get("clinical_significance") or [])
        if not ensembl_sig:
            for coloc in result.get("colocated_variants") or []:
                ensembl_sig.extend(coloc.get("clin_sig") or [])
        ensembl_sig = list(dict.fromkeys(ensembl_sig))

        clinvar_info = clinvar_results.get(rsid) or {}
        classification = classify.classify_variant(
            clinvar_info.get("records") or [],
            ensembl_sig,
            clinvar_errors.get(rsid) if rsid else None,
        )
        if _is_multi_allelic(variant["ref"], variant["alts"]):
            classification["notes"].append(
                "This rsID has several ALT alleles. ClinVar records may describe different alleles; "
                "check the VCV accessions before using the badge."
            )
        variant["clinvar"] = classification

        frequency = classify.parse_frequency(result, variant["alt"])
        frequency = classify.apply_ensembl_maf(frequency, variation_info.get("maf"))
        variant["frequency"] = frequency

        variant["flags"] = _flags_for(
            assembly,
            result,
            transcripts,
            variant["alts"],
            variant["canonical_source"],
            classification,
        )
        variant["evidence_gaps"] = (
            classify.build_evidence_gaps(variant) if classification["is_vus"] else None
        )
        variant["links"] = _links(
            assembly,
            rsid,
            variant["chrom"],
            variant["pos"],
            variant["ref"],
            variant["alt"],
            classification.get("accessions") or [],
        )

    summary = classify.summarize(variants)
    summary["failed"] = len(errors)

    warnings: list[str] = []
    if parsed.duplicates:
        warnings.append(f"{parsed.duplicates} duplicate input line(s) were ignored.")
    if parsed.rejected:
        warnings.append(
            f"{len(parsed.rejected)} input line(s) could not be parsed and were not sent to Ensembl."
        )
    if clinvar_failed and not clinvar_ok:
        warnings.append(
            "ClinVar E-utilities were unavailable. Badges fall back to Ensembl's ClinVar-derived "
            "annotations, which do not include review status."
        )
    elif clinvar_failed:
        warnings.append(
            f"ClinVar lookup failed for {clinvar_failed} of {len(all_rsids)} variants; those badges use "
            "Ensembl annotations without review status."
        )

    elapsed_ms = int((time.monotonic() - started) * 1000)
    now = datetime.now(timezone.utc)
    meta = {
        "app_version": APP_VERSION,
        "methodology_version": METHODOLOGY_VERSION,
        "assembly": assembly,
        "assembly_label": ASSEMBLIES[assembly]["label"],
        "assembly_description": ASSEMBLIES[assembly]["description"],
        "ensembl_host": client.host,
        "clinvar_source": "NCBI ClinVar via E-utilities (esearch + esummary)",
        "generated_at": now.isoformat(timespec="seconds").replace("+00:00", "Z"),
        "generated_at_display": now.strftime("%Y-%m-%d %H:%M UTC"),
        "elapsed_ms": elapsed_ms,
        "input_count": parsed.submitted_lines,
        "analyzed_count": len(variants),
        "failed_count": len(errors),
        "duplicate_count": parsed.duplicates,
        "disclaimer": DISCLAIMER,
        "privacy_note": PRIVACY_NOTE,
        "cache": cache_stats(),
    }

    return {
        "meta": meta,
        "summary": summary,
        "variants": variants,
        "errors": errors,
        "warnings": warnings,
    }
