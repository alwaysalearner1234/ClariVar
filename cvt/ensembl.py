"""Ensembl REST client: batch VEP, Variant Recoder, gene lookup and variation."""

from __future__ import annotations

import logging
from typing import Any, Iterable
from urllib.parse import quote

from .cache import LOOKUP_CACHE, RECODER_CACHE, VARIATION_CACHE, VEP_CACHE, stable_key
from .config import ASSEMBLIES
from .net import ENSEMBL_LIMITER, UpstreamError, request_json

log = logging.getLogger(__name__)

BATCH_SIZE = 100
VEP_ENDPOINTS = {
    "rsid": ("/vep/human/id", "ids"),
    "hgvs": ("/vep/human/hgvs", "hgvs_notations"),
    "region": ("/vep/human/region", "variants"),
}

TRANSCRIPT_FIELDS = (
    "transcript_id",
    "gene_id",
    "gene_symbol",
    "biotype",
    "consequence_terms",
    "impact",
    "hgvsc",
    "hgvsp",
    "sift_prediction",
    "sift_score",
    "polyphen_prediction",
    "polyphen_score",
    "amino_acids",
    "codons",
    "protein_start",
    "protein_end",
    "cdna_start",
    "cdna_end",
    "cds_start",
    "cds_end",
    "exon",
    "intron",
    "strand",
    "variant_allele",
    "flags",
    "tsl",
    "source",
    "distance",
    "canonical",
    "mane_select",
    "mane_plus_clinical",
)

COLOCATED_FIELDS = (
    "id",
    "clin_sig",
    "clin_sig_allele",
    "frequencies",
    "allele_string",
    "phenotype_or_disease",
    "seq_region_name",
    "start",
    "end",
    "strand",
    "somatic",
)


def _chunks(values: list[str], size: int = BATCH_SIZE) -> Iterable[list[str]]:
    for index in range(0, len(values), size):
        yield values[index : index + size]


def quote_segment(value: str) -> str:
    """Percent-encode an ID/HGVS for use inside a URL path (e.g. ``>`` -> ``%3E``)."""
    return quote(value, safe="")


def _trim_transcript(tx: dict[str, Any]) -> dict[str, Any]:
    trimmed = {field: tx[field] for field in TRANSCRIPT_FIELDS if field in tx}
    trimmed["consequence_terms"] = list(tx.get("consequence_terms") or [])
    return trimmed


def _trim_vep_result(item: dict[str, Any]) -> dict[str, Any]:
    trimmed = {
        key: item.get(key)
        for key in (
            "input",
            "id",
            "assembly_name",
            "seq_region_name",
            "start",
            "end",
            "strand",
            "allele_string",
            "most_severe_consequence",
        )
        if key in item
    }
    trimmed["transcript_consequences"] = [
        _trim_transcript(tx) for tx in item.get("transcript_consequences") or []
    ]
    trimmed["colocated_variants"] = [
        {field: coloc[field] for field in COLOCATED_FIELDS if field in coloc}
        for coloc in item.get("colocated_variants") or []
    ]
    trimmed["intergenic_consequences"] = [
        {
            "consequence_terms": list(consequence.get("consequence_terms") or []),
            "impact": consequence.get("impact"),
            "variant_allele": consequence.get("variant_allele"),
        }
        for consequence in item.get("intergenic_consequences") or []
    ]
    return trimmed


def _merge_vep_results(existing: dict[str, Any], incoming: dict[str, Any]) -> dict[str, Any]:
    merged = dict(existing)
    seen = {
        (tx.get("transcript_id"), tuple(tx.get("consequence_terms") or []), tx.get("hgvsc"))
        for tx in merged.get("transcript_consequences", [])
    }
    for tx in incoming.get("transcript_consequences", []):
        key = (tx.get("transcript_id"), tuple(tx.get("consequence_terms") or []), tx.get("hgvsc"))
        if key not in seen:
            merged.setdefault("transcript_consequences", []).append(tx)
            seen.add(key)
    coloc_ids = {coloc.get("id") for coloc in merged.get("colocated_variants", [])}
    for coloc in incoming.get("colocated_variants", []):
        if coloc.get("id") not in coloc_ids:
            merged.setdefault("colocated_variants", []).append(coloc)
            coloc_ids.add(coloc.get("id"))
    if not merged.get("most_severe_consequence"):
        merged["most_severe_consequence"] = incoming.get("most_severe_consequence")
    return merged


class EnsemblClient:
    def __init__(self, assembly: str):
        if assembly not in ASSEMBLIES:
            raise ValueError(f"Unsupported assembly: {assembly}")
        self.assembly = assembly
        self.host = ASSEMBLIES[assembly]["host"]
        self.limiter = ENSEMBL_LIMITER

    # ------------------------------------------------------------------ VEP
    def vep_batch(
        self, kind: str, values: list[str], allow_get_fallback: bool = True
    ) -> tuple[dict[str, dict], dict[str, str]]:
        """Annotate values with VEP. Returns (results_by_input, errors_by_input)."""
        if kind not in VEP_ENDPOINTS:
            raise ValueError(f"Unknown VEP input kind: {kind}")
        path, body_key = VEP_ENDPOINTS[kind]

        unique = list(dict.fromkeys(values))
        results: dict[str, dict] = {}
        errors: dict[str, str] = {}
        pending: list[str] = []

        for value in unique:
            cached = VEP_CACHE.get(stable_key(self.assembly, kind, value))
            if cached is not None:
                results[value] = cached
            else:
                pending.append(value)

        for chunk in _chunks(pending):
            try:
                data = request_json(
                    "POST",
                    f"{self.host}{path}",
                    params={"hgvs": 1, "canonical": 1, "mane": 1},
                    json_body={body_key: chunk},
                    limiter=self.limiter,
                    label=f"Ensembl VEP ({kind})",
                    retries=5,
                )
            except UpstreamError as exc:
                for value in chunk:
                    errors[value] = str(exc)
                log.warning("VEP batch failed for %d inputs: %s", len(chunk), exc)
                continue

            if isinstance(data, dict) and data.get("error"):
                for value in chunk:
                    errors[value] = str(data["error"])
                continue
            if not isinstance(data, list):
                for value in chunk:
                    errors[value] = "Unexpected response from Ensembl VEP."
                continue

            matched: set[str] = set()
            for item in data:
                if not isinstance(item, dict):
                    continue
                if item.get("error"):
                    value = item.get("input") or ""
                    if value in chunk:
                        errors[value] = str(item["error"])
                        matched.add(value)
                    continue
                value = item.get("input")
                if value not in chunk:
                    continue
                matched.add(value)
                trimmed = _trim_vep_result(item)
                if value in results:
                    results[value] = _merge_vep_results(results[value], trimmed)
                else:
                    results[value] = trimmed
                VEP_CACHE.set(stable_key(self.assembly, kind, value), results[value])

            for value in chunk:
                if value not in matched and value not in results:
                    errors[value] = "Ensembl VEP returned no annotation for this input."

        # A handful of inputs can be rejected by a batch even when the rest
        # succeed. Retry those individually through the percent-encoded GET
        # endpoint (this is also how HGVS strings containing '>' are handled).
        if allow_get_fallback:
            fallback = [value for value in pending if value in errors][:10]
            for value in fallback:
                try:
                    item = self.vep_one(kind, value)
                except UpstreamError as exc:
                    errors[value] = str(exc)
                    continue
                if item:
                    results[value] = item
                    errors.pop(value, None)
                    VEP_CACHE.set(stable_key(self.assembly, kind, value), item)

        if not results and errors:
            raise UpstreamError(next(iter(errors.values())), source="Ensembl VEP")
        return results, errors

    def vep_one(self, kind: str, value: str) -> dict | None:
        path, _ = VEP_ENDPOINTS[kind]
        url = f"{self.host}{path}/{quote_segment(value)}"
        data = request_json(
            "GET",
            url,
            params={"hgvs": 1, "canonical": 1, "mane": 1},
            limiter=self.limiter,
            label=f"Ensembl VEP ({kind})",
            retries=4,
        )
        if isinstance(data, dict):
            if data.get("error"):
                raise UpstreamError(str(data["error"]), source="Ensembl VEP")
            return None
        if isinstance(data, list):
            for item in data:
                if isinstance(item, dict) and not item.get("error"):
                    return _trim_vep_result(item)
            for item in data:
                if isinstance(item, dict) and item.get("error"):
                    raise UpstreamError(str(item["error"]), source="Ensembl VEP")
        return None

    # -------------------------------------------------------------- Recoder
    def recoder_batch(self, values: list[str]) -> tuple[dict[str, dict], dict[str, str]]:
        unique = list(dict.fromkeys(values))
        results: dict[str, dict] = {}
        errors: dict[str, str] = {}
        pending: list[str] = []

        for value in unique:
            cached = RECODER_CACHE.get(stable_key(self.assembly, "recoder", value))
            if cached is not None:
                results[value] = cached
            else:
                pending.append(value)

        for chunk in _chunks(pending):
            try:
                data = request_json(
                    "POST",
                    f"{self.host}/variant_recoder/human",
                    json_body={"ids": chunk},
                    limiter=self.limiter,
                    label="Ensembl Variant Recoder",
                    retries=4,
                )
            except UpstreamError as exc:
                for value in chunk:
                    errors[value] = str(exc)
                continue

            if isinstance(data, dict) and data.get("error"):
                for value in chunk:
                    errors[value] = str(data["error"])
                continue
            if not isinstance(data, list):
                for value in chunk:
                    errors[value] = "Unexpected response from Ensembl Variant Recoder."
                continue

            matched: set[str] = set()
            for entry in data:
                if not isinstance(entry, dict):
                    continue
                if entry.get("error"):
                    continue
                input_value = next(
                    (
                        record.get("input")
                        for record in entry.values()
                        if isinstance(record, dict) and record.get("input")
                    ),
                    None,
                )
                if not input_value:
                    continue
                matched.add(input_value)
                record = results.setdefault(
                    input_value,
                    {
                        "input": input_value,
                        "ids": [],
                        "hgvsg": [],
                        "spdi": [],
                        "hgvsc": [],
                        "hgvsp": [],
                        "alleles": {},
                    },
                )
                for allele, payload in entry.items():
                    if not isinstance(payload, dict):
                        continue
                    for field, target in (
                        ("id", "ids"),
                        ("hgvsg", "hgvsg"),
                        ("spdi", "spdi"),
                        ("hgvsc", "hgvsc"),
                        ("hgvsp", "hgvsp"),
                    ):
                        for item in payload.get(field) or []:
                            if item not in record[target]:
                                record[target].append(item)
                    record["alleles"][allele] = {
                        "ids": payload.get("id") or [],
                        "spdi": payload.get("spdi") or [],
                        "hgvsg": payload.get("hgvsg") or [],
                    }

            for value in chunk:
                if value in results:
                    RECODER_CACHE.set(stable_key(self.assembly, "recoder", value), results[value])
                elif value not in matched and value not in errors:
                    errors[value] = "Ensembl Variant Recoder returned no mapping for this input."

        return results, errors

    # --------------------------------------------------------------- Lookup
    def canonical_transcripts(self, gene_ids: list[str]) -> dict[str, dict]:
        """Return gene_id -> {canonical, biotype, transcripts} for the assembly."""
        unique = list(dict.fromkeys(gene for gene in gene_ids if gene))
        output: dict[str, dict] = {}
        pending: list[str] = []

        for gene in unique:
            cached = LOOKUP_CACHE.get(stable_key(self.assembly, "gene", gene))
            if cached is not None:
                output[gene] = cached
            else:
                pending.append(gene)

        for chunk in _chunks(pending):
            try:
                data = request_json(
                    "POST",
                    f"{self.host}/lookup/id",
                    params={"expand": 1},
                    json_body={"ids": chunk},
                    limiter=self.limiter,
                    label="Ensembl Lookup",
                    retries=3,
                )
            except UpstreamError as exc:
                log.warning("Gene lookup failed for %d genes: %s", len(chunk), exc)
                continue

            if not isinstance(data, dict):
                continue
            for gene in chunk:
                payload = data.get(gene)
                if not isinstance(payload, dict):
                    continue
                transcripts = {}
                canonical = None
                for tx in payload.get("Transcript") or []:
                    tx_id = tx.get("id")
                    if not tx_id:
                        continue
                    transcripts[tx_id] = {
                        "biotype": tx.get("biotype"),
                        "is_canonical": bool(tx.get("is_canonical")),
                        "display_name": tx.get("display_name"),
                    }
                    if tx.get("is_canonical") and canonical is None:
                        canonical = tx_id
                info = {
                    "gene_id": gene,
                    "gene_symbol": payload.get("display_name"),
                    "canonical": canonical,
                    "transcripts": transcripts,
                }
                output[gene] = info
                LOOKUP_CACHE.set(stable_key(self.assembly, "gene", gene), info)

        return output

    # ------------------------------------------------------------ Variation
    def variation_batch(self, rsids: list[str]) -> dict[str, dict]:
        unique = list(dict.fromkeys(rsid for rsid in rsids if rsid))
        output: dict[str, dict] = {}
        pending: list[str] = []

        for rsid in unique:
            cached = VARIATION_CACHE.get(stable_key(self.assembly, "variation", rsid))
            if cached is not None:
                output[rsid] = cached
            else:
                pending.append(rsid)

        for chunk in _chunks(pending):
            try:
                data = request_json(
                    "POST",
                    f"{self.host}/variation/human",
                    json_body={"ids": chunk},
                    limiter=self.limiter,
                    label="Ensembl Variation",
                    retries=3,
                )
            except UpstreamError as exc:
                log.warning("Variation lookup failed for %d rsIDs: %s", len(chunk), exc)
                continue

            if not isinstance(data, dict):
                continue
            for rsid in chunk:
                payload = data.get(rsid)
                if not isinstance(payload, dict):
                    continue
                info = {
                    "name": payload.get("name"),
                    "clinical_significance": payload.get("clinical_significance") or [],
                    "maf": payload.get("MAF"),
                    "minor_allele": payload.get("minor_allele"),
                    "mappings": payload.get("mappings") or [],
                    "var_class": payload.get("var_class"),
                }
                output[rsid] = info
                VARIATION_CACHE.set(stable_key(self.assembly, "variation", rsid), info)

        return output
