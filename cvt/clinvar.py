"""Minimal NCBI ClinVar client built on E-utilities (no API key required)."""

from __future__ import annotations

import logging
import os
from typing import Any, Iterable

from .cache import CLINVAR_CACHE
from .net import NCBI_LIMITER, UpstreamError, request_json

log = logging.getLogger(__name__)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SEARCH_CHUNK = 20
SUMMARY_CHUNK = 100


def _chunks(values: list[str], size: int) -> Iterable[list[str]]:
    for index in range(0, len(values), size):
        yield values[index : index + size]


def _clean(value: Any) -> str:
    return " ".join(str(value or "").split())


def _extract_record(payload: dict[str, Any]) -> dict[str, Any] | None:
    germline = payload.get("germline_classification") or {}
    description = _clean(germline.get("description"))
    if not description:
        return None

    variation_set = payload.get("variation_set") or []
    cdna = ""
    protein = ""
    if variation_set:
        cdna = _clean(variation_set[0].get("cdna_change"))
        protein = _clean(variation_set[0].get("protein_change"))

    conditions = []
    for trait in germline.get("trait_set") or []:
        name = _clean(trait.get("trait_name"))
        if name and name not in conditions:
            conditions.append(name)

    return {
        "accession": payload.get("accession"),
        "accession_version": payload.get("accession_version"),
        "title": _clean(payload.get("title")),
        "obj_type": _clean(payload.get("obj_type")),
        "classification": description,
        "review_status": _clean(germline.get("review_status")),
        "last_evaluated": _clean(germline.get("last_evaluated")),
        "conditions": conditions,
        "cdna_change": cdna,
        "protein_change": protein,
        "source": "ClinVar",
    }


def _record_rsids(payload: dict[str, Any]) -> set[str]:
    found: set[str] = set()
    for variation in payload.get("variation_set") or []:
        for xref in variation.get("variation_xrefs") or []:
            if xref.get("db_source") == "dbSNP" and xref.get("db_id"):
                found.add(f"rs{xref['db_id']}")
    return found


class ClinVarClient:
    def __init__(self) -> None:
        self.api_key = os.environ.get("NCBI_API_KEY")
        self.limiter = NCBI_LIMITER

    def _params(self, extra: dict[str, Any]) -> dict[str, Any]:
        params = {"retmode": "json", "tool": "genomex_cvt_explorer"}
        if self.api_key:
            params["api_key"] = self.api_key
        params.update(extra)
        return params

    def lookup(self, rsids: list[str]) -> tuple[dict[str, dict], dict[str, str]]:
        """Return (rsID -> {"records": [...]}, rsID -> error)."""
        unique = list(dict.fromkeys(rsid.lower() for rsid in rsids if rsid))
        results: dict[str, dict] = {}
        errors: dict[str, str] = {}
        pending: list[str] = []

        for rsid in unique:
            cached = CLINVAR_CACHE.get(("clinvar", rsid))
            if cached is not None:
                results[rsid] = cached
            else:
                pending.append(rsid)

        for chunk in _chunks(pending, SEARCH_CHUNK):
            try:
                term = " OR ".join(chunk)
                search = request_json(
                    "GET",
                    f"{EUTILS}/esearch.fcgi",
                    params=self._params({"db": "clinvar", "retmax": 500, "term": term}),
                    limiter=self.limiter,
                    label="ClinVar search",
                    retries=3,
                )
                id_list = (search.get("esearchresult") or {}).get("idlist") or []
            except (UpstreamError, AttributeError) as exc:
                message = str(exc)
                for rsid in chunk:
                    errors[rsid] = message
                continue

            if not id_list:
                for rsid in chunk:
                    info = {"records": []}
                    results[rsid] = info
                    CLINVAR_CACHE.set(("clinvar", rsid), info)
                continue

            summaries: list[dict[str, Any]] = []
            summary_failed = False
            for summary_chunk in _chunks(id_list, SUMMARY_CHUNK):
                try:
                    data = request_json(
                        "GET",
                        f"{EUTILS}/esummary.fcgi",
                        params=self._params(
                            {"db": "clinvar", "id": ",".join(summary_chunk)}
                        ),
                        limiter=self.limiter,
                        label="ClinVar summary",
                        retries=3,
                    )
                except UpstreamError as exc:
                    summary_failed = True
                    message = str(exc)
                    break
                result = data.get("result") or {}
                for uid in result.get("uids") or []:
                    payload = result.get(uid)
                    if isinstance(payload, dict):
                        summaries.append(payload)

            if summary_failed:
                for rsid in chunk:
                    errors[rsid] = message
                continue

            by_rsid: dict[str, list[dict[str, Any]]] = {rsid: [] for rsid in chunk}
            for payload in summaries:
                record = _extract_record(payload)
                if not record:
                    continue
                for rsid in _record_rsids(payload):
                    if rsid in by_rsid:
                        if record not in by_rsid[rsid]:
                            by_rsid[rsid].append(record)

            for rsid in chunk:
                info = {"records": by_rsid.get(rsid, [])}
                results[rsid] = info
                CLINVAR_CACHE.set(("clinvar", rsid), info)

        return results, errors
