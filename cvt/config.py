"""Application-wide constants for the Clinical Variant Triage & VUS Explorer."""

APP_NAME = "Clinical Variant Triage & VUS Explorer"
APP_VERSION = "1.0.0"
METHODOLOGY_VERSION = "2026.1"

MAX_VARIANTS = 200
MAX_INPUT_CHARS = 40_000
MAX_LINE_CHARS = 600

DEFAULT_ASSEMBLY = "GRCh38"

ASSEMBLIES = {
    "GRCh38": {
        "label": "GRCh38",
        "description": "Current human reference (hg38)",
        "host": "https://rest.ensembl.org",
    },
    "GRCh37": {
        "label": "GRCh37",
        "description": "Legacy human reference (hg19)",
        "host": "https://grch37.rest.ensembl.org",
    },
}

# RefSeq chromosome accessions. Used to detect assembly mismatches before a
# coordinate ever reaches Ensembl, so GRCh37 and GRCh38 coordinates cannot be
# silently interpreted against the wrong reference.
CHROM_ACCESSION = {
    "GRCh38": {
        "1": "NC_000001.11",
        "2": "NC_000002.12",
        "3": "NC_000003.12",
        "4": "NC_000004.12",
        "5": "NC_000005.10",
        "6": "NC_000006.12",
        "7": "NC_000007.14",
        "8": "NC_000008.11",
        "9": "NC_000009.12",
        "10": "NC_000010.11",
        "11": "NC_000011.10",
        "12": "NC_000012.12",
        "13": "NC_000013.11",
        "14": "NC_000014.9",
        "15": "NC_000015.10",
        "16": "NC_000016.10",
        "17": "NC_000017.11",
        "18": "NC_000018.10",
        "19": "NC_000019.10",
        "20": "NC_000020.11",
        "21": "NC_000021.9",
        "22": "NC_000022.11",
        "X": "NC_000023.11",
        "Y": "NC_000024.10",
        "MT": "NC_012920.1",
    },
    "GRCh37": {
        "1": "NC_000001.10",
        "2": "NC_000002.11",
        "3": "NC_000003.11",
        "4": "NC_000004.11",
        "5": "NC_000005.9",
        "6": "NC_000006.11",
        "7": "NC_000007.13",
        "8": "NC_000008.10",
        "9": "NC_000009.11",
        "10": "NC_000010.10",
        "11": "NC_000011.9",
        "12": "NC_000012.11",
        "13": "NC_000013.10",
        "14": "NC_000014.8",
        "15": "NC_000015.9",
        "16": "NC_000016.9",
        "17": "NC_000017.10",
        "18": "NC_000018.9",
        "19": "NC_000019.9",
        "20": "NC_000020.10",
        "21": "NC_000021.8",
        "22": "NC_000022.10",
        "X": "NC_000023.10",
        "Y": "NC_000024.9",
        "MT": "NC_012920.1",
    },
}

ACCESSION_ASSEMBLY = {
    accession: assembly
    for assembly, accessions in CHROM_ACCESSION.items()
    for accession in accessions.values()
}

# Accessions that identify a reference sequence without pinning a chromosome
# in our map (RefSeqGene, LRG, etc.). We accept them but cannot assembly-check.
PASSTHROUGH_ACCESSION_PREFIXES = ("NG_", "NT_", "NW_", "LRG_", "NC_012920")

DISCLAIMER = (
    "EDUCATIONAL AND RESEARCH USE ONLY. This tool is not a medical device and does not "
    "provide a clinical diagnosis, an ACMG/AMP classification, or medical advice. Predicted "
    "molecular consequence and allele rarity are not evidence that a variant causes disease. "
    "Classifications are uncurated restatements of ClinVar/Ensembl annotations and may be "
    "incomplete, outdated, or wrong. Confirm every variant in ClinVar, gnomAD, and the primary "
    "literature, and involve a certified clinical genetics professional before any clinical use."
)

PRIVACY_NOTE = (
    "Privacy: paste synthetic or public variants only. Never enter identifiable patient data "
    "(names, medical record numbers, dates of birth, pedigrees, or any protected health "
    "information). Submitted variants are sent to Ensembl and NCBI for annotation and are not "
    "stored by this application."
)

DATA_SOURCES = [
    {
        "name": "Ensembl REST — Variant Recoder",
        "detail": "Maps rsIDs, HGVS, SPDI and VCF-style alleles to coordinates, alleles and HGVS.",
        "url": "https://rest.ensembl.org/documentation/info/variant_recoder",
    },
    {
        "name": "Ensembl REST — VEP (batch POST)",
        "detail": "Returns every transcript consequence, canonical flags and gnomAD frequencies.",
        "url": "https://rest.ensembl.org/documentation/info/vep_id_post",
    },
    {
        "name": "Ensembl REST — Variation & Lookup",
        "detail": "Adds ClinVar-derived significance strings and canonical transcript metadata.",
        "url": "https://rest.ensembl.org/documentation/info/variation_id",
    },
    {
        "name": "NCBI ClinVar (E-utilities)",
        "detail": "Germline classification, review status, conditions and VCV accessions.",
        "url": "https://www.ncbi.nlm.nih.gov/clinvar/",
    },
]

USER_AGENT = (
    "GenomeX2026-ClinicalVariantTriage/1.0 "
    "(educational variant triage; +https://rest.ensembl.org)"
)
