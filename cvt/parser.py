"""Parse and normalise user input without ever mixing reference assemblies."""

from __future__ import annotations

import html
import re
from dataclasses import dataclass, field

from .config import (
    ACCESSION_ASSEMBLY,
    CHROM_ACCESSION,
    MAX_LINE_CHARS,
    MAX_VARIANTS,
)


class InputError(ValueError):
    """User-facing validation error."""


RSID_RE = re.compile(r"^rs\d+$", re.IGNORECASE)
SPDI_RE = re.compile(
    r"^(?P<accession>[A-Z]{2}_\d+(?:\.\d+)?):(?P<pos>\d+):(?P<deleted>[ACGTNacgtn]*):(?P<inserted>[ACGTNacgtn]*)$"
)
COMPACT_REGION_RE = re.compile(
    r"^(?P<chrom>chr)?(?P<seq>[0-9]{1,2}|X|Y|MT|M):(?P<pos>\d+):(?P<ref>[ACGTNacgtn]+)[/>](?P<alt>[ACGTNacgtn]+)$",
    re.IGNORECASE,
)
HGVS_RE = re.compile(r"^[A-Za-z0-9_.\-]+:\s*[cgnmpr]\.", re.IGNORECASE)
GENOMIC_ACCESSION_RE = re.compile(r"^(NC_\d+(?:\.\d+)?|NG_\d+(?:\.\d+)?|NT_\d+(?:\.\d+)?|NW_\d+(?:\.\d+)?|LRG_\d+)", re.IGNORECASE)
ALLELE_RE = re.compile(r"^[ACGTN]+$", re.IGNORECASE)


@dataclass
class ParsedInput:
    raw: str
    cleaned: str
    kind: str
    api_value: str
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    accession: str | None = None
    error: str | None = None


@dataclass
class ParseResult:
    items: list[ParsedInput] = field(default_factory=list)
    rejected: list[ParsedInput] = field(default_factory=list)
    duplicates: int = 0
    submitted_lines: int = 0

    @property
    def total(self) -> int:
        return len(self.items) + len(self.rejected)


def normalize_chrom(value: str) -> str:
    chrom = value.strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    chrom = chrom.upper()
    if chrom in {"M", "MT", "MITO"}:
        return "MT"
    if chrom in {"23"}:
        return "X"
    if chrom in {"24"}:
        return "Y"
    if chrom.isdigit():
        return str(int(chrom))
    return chrom


def clean_line(line: str) -> str:
    text = html.unescape(line)
    text = (
        text.replace("\u00a0", " ")
        .replace("\u200b", "")
        .replace("\u200c", "")
        .replace("\u200d", "")
        .replace("\ufeff", "")
    )
    return text.strip()


def _assembly_mismatch(accession: str, assembly: str) -> str | None:
    if accession == "NC_012920.1":  # mitochondrial accession is shared by GRCh37 and GRCh38
        return None
    actual = ACCESSION_ASSEMBLY.get(accession)
    if actual and actual != assembly:
        return (
            f"{accession} is a {actual} accession but {assembly} is selected. "
            f"Switch the reference assembly to {actual}; coordinates are never converted automatically."
        )
    return None


def _parse_vcf_tokens(tokens: list[str], raw: str, assembly: str) -> ParsedInput:
    if len(tokens) < 4:
        return ParsedInput(raw, raw, "vcf", "", error="VCF lines need CHROM POS REF ALT.")
    if len(tokens) >= 5:
        chrom_token, pos_token, _id, ref, alt = tokens[0], tokens[1], tokens[2], tokens[3], tokens[4]
    else:
        chrom_token, pos_token, ref, alt = tokens[0], tokens[1], tokens[2], tokens[3]

    if not pos_token.isdigit():
        return ParsedInput(raw, raw, "vcf", "", error=f"'{pos_token}' is not a numeric VCF position.")
    if "," in alt:
        return ParsedInput(
            raw,
            raw,
            "vcf",
            "",
            error="Multi-allelic ALT columns are not supported; split the line so each row has one ALT allele.",
        )
    if alt.startswith("<") or alt == "*" or alt == ".":
        return ParsedInput(
            raw,
            raw,
            "vcf",
            "",
            error="Symbolic, star and missing ALT alleles are not supported.",
        )
    if not ALLELE_RE.match(ref) or not (ALLELE_RE.match(alt) or alt == "-"):
        return ParsedInput(
            raw,
            raw,
            "vcf",
            "",
            error="REF and ALT must contain only A/C/G/T/N bases (or '-' for a deletion).",
        )
    if ref.upper() == alt.upper():
        return ParsedInput(raw, raw, "vcf", "", error="REF and ALT alleles are identical.")

    chrom = normalize_chrom(chrom_token)
    if chrom not in CHROM_ACCESSION[assembly]:
        return ParsedInput(raw, raw, "vcf", "", error=f"Unrecognised chromosome '{chrom_token}'.")

    pos = int(pos_token)
    end = pos + len(ref) - 1
    api_value = f"{chrom} {pos} {end} {ref.upper()}/{alt.upper()}"
    return ParsedInput(
        raw=raw,
        cleaned=raw,
        kind="vcf",
        api_value=api_value,
        chrom=chrom,
        pos=pos,
        ref=ref.upper(),
        alt=alt.upper(),
    )


def _parse_compact_region(match: re.Match[str], raw: str, assembly: str) -> ParsedInput:
    chrom = normalize_chrom(match.group("seq"))
    if chrom not in CHROM_ACCESSION[assembly]:
        return ParsedInput(raw, raw, "vcf", "", error=f"Unrecognised chromosome '{match.group('seq')}'.")
    pos = int(match.group("pos"))
    ref = match.group("ref").upper()
    alt = match.group("alt").upper()
    if ref == alt:
        return ParsedInput(raw, raw, "vcf", "", error="REF and ALT alleles are identical.")
    return ParsedInput(
        raw=raw,
        cleaned=raw,
        kind="vcf",
        api_value=f"{chrom} {pos} {pos + len(ref) - 1} {ref}/{alt}",
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
    )


def _parse_spdi(match: re.Match[str], raw: str, assembly: str) -> ParsedInput:
    accession = match.group("accession").upper()
    mismatch = _assembly_mismatch(accession, assembly)
    if mismatch:
        return ParsedInput(raw, raw, "spdi", "", accession=accession, error=mismatch)

    chrom = next(
        (c for c, acc in CHROM_ACCESSION[assembly].items() if acc == accession), None
    )
    if chrom is None:
        return ParsedInput(
            raw,
            raw,
            "spdi",
            "",
            accession=accession,
            error=f"{accession} is not a chromosome accession for {assembly}.",
        )

    position0 = int(match.group("pos"))
    deleted = match.group("deleted").upper()
    inserted = match.group("inserted").upper()
    if not deleted and not inserted:
        return ParsedInput(raw, raw, "spdi", "", accession=accession, error="SPDI has no deleted or inserted sequence.")
    if not deleted:
        return ParsedInput(
            raw,
            raw,
            "spdi",
            "",
            accession=accession,
            error="Insertion-only SPDI needs an anchor base; use HGVS or a VCF-style line instead.",
        )
    if deleted == inserted:
        return ParsedInput(raw, raw, "spdi", "", accession=accession, error="SPDI deleted and inserted sequences are identical.")

    alt = inserted or "-"
    start = position0 + 1
    end = position0 + len(deleted)
    return ParsedInput(
        raw=raw,
        cleaned=raw,
        kind="spdi",
        api_value=f"{chrom} {start} {end} {deleted}/{alt}",
        chrom=chrom,
        pos=start,
        ref=deleted,
        alt=alt,
        accession=accession,
    )


def _parse_hgvs(raw: str, assembly: str) -> ParsedInput:
    match = GENOMIC_ACCESSION_RE.match(raw)
    if match:
        accession = match.group(1).upper()
        if accession.startswith("NC_"):
            mismatch = _assembly_mismatch(accession, assembly)
            if mismatch:
                return ParsedInput(raw, raw, "hgvs", "", accession=accession, error=mismatch)
    return ParsedInput(raw=raw, cleaned=raw, kind="hgvs", api_value=raw, accession=match.group(1).upper() if match else None)


def parse_one(raw_line: str, assembly: str) -> ParsedInput:
    raw = clean_line(raw_line)
    if len(raw) > MAX_LINE_CHARS:
        return ParsedInput(raw, raw, "unknown", "", error=f"Line is longer than {MAX_LINE_CHARS} characters.")

    if RSID_RE.match(raw):
        return ParsedInput(raw=raw, cleaned=raw, kind="rsid", api_value=raw.lower())

    spdi = SPDI_RE.match(raw)
    if spdi:
        return _parse_spdi(spdi, raw, assembly)

    compact = COMPACT_REGION_RE.match(raw)
    if compact:
        return _parse_compact_region(compact, raw, assembly)

    if HGVS_RE.match(raw):
        return _parse_hgvs(raw, assembly)

    tokens = raw.split()
    if len(tokens) >= 4:
        return _parse_vcf_tokens(tokens, raw, assembly)

    return ParsedInput(
        raw=raw,
        cleaned=raw,
        kind="unknown",
        api_value="",
        error="Unrecognised input. Use an rsID, HGVS, SPDI, or a VCF-style line (CHROM POS ID REF ALT).",
    )


def parse_inputs(text: str, assembly: str) -> ParseResult:
    if not text or not text.strip():
        raise InputError("Paste at least one variant to run triage.")

    raw_lines = text.splitlines()
    candidates = []
    for line in raw_lines:
        cleaned = clean_line(line)
        if not cleaned or cleaned.startswith("#") or cleaned.startswith("//"):
            continue
        candidates.append(line)

    if not candidates:
        raise InputError("No variants found. Paste one variant per line.")
    if len(candidates) > MAX_VARIANTS:
        raise InputError(
            f"{len(candidates)} variants submitted; the limit is {MAX_VARIANTS} per run. "
            "Split the list and run again."
        )

    result = ParseResult(submitted_lines=len(candidates))
    seen: set[str] = set()
    for line in candidates:
        parsed = parse_one(line, assembly)
        if parsed.error:
            result.rejected.append(parsed)
            continue
        key = parsed.api_value.lower()
        if key in seen:
            result.duplicates += 1
            continue
        seen.add(key)
        result.items.append(parsed)
    return result
