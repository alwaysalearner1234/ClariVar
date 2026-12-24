import unittest

from cvt.classify import build_evidence_gaps, summarize
from cvt.triage import (
    _build_transcripts,
    _candidate_rsid,
    _flags_for,
    _is_multi_allelic,
)


class MultiAllelicTests(unittest.TestCase):
    def test_true_snv_multi_allelic(self):
        self.assertTrue(_is_multi_allelic("G", ["A", "C", "T"]))

    def test_redundant_indel_repeat_is_not_flagged(self):
        self.assertFalse(_is_multi_allelic("TCTT", ["T", "TCTTCTT"]))

    def test_single_alt(self):
        self.assertFalse(_is_multi_allelic("A", ["G"]))

    def test_missing_ref(self):
        self.assertFalse(_is_multi_allelic(None, ["A", "G"]))


class TranscriptTests(unittest.TestCase):
    def raw(self, transcript_id, **overrides):
        payload = {
            "transcript_id": transcript_id,
            "gene_id": "ENSG00000000001",
            "gene_symbol": "GENE1",
            "biotype": "protein_coding",
            "canonical": 0,
            "consequence_terms": ["missense_variant"],
            "impact": "MODERATE",
            "hgvsc": f"{transcript_id}:c.1A>G",
            "variant_allele": "G",
        }
        payload.update(overrides)
        return payload

    def test_canonical_transcripts_sort_first(self):
        transcripts = _build_transcripts(
            [
                self.raw("ENST00000000002", impact="MODIFIER", canonical=0),
                self.raw("ENST00000000001", canonical=1),
            ],
            {},
        )
        self.assertEqual(transcripts[0]["transcript_id"], "ENST00000000001")
        self.assertTrue(transcripts[0]["is_canonical"])

    def test_gene_lookup_supplies_canonical_and_biotype(self):
        transcripts = _build_transcripts(
            [self.raw("ENST00000000003", biotype=None, canonical=0)],
            {
                "ENSG00000000001": {
                    "canonical": "ENST00000000003",
                    "gene_symbol": "GENE1",
                    "transcripts": {"ENST00000000003": {"biotype": "protein_coding"}},
                }
            },
        )
        self.assertTrue(transcripts[0]["is_canonical"])
        self.assertEqual(transcripts[0]["biotype"], "protein_coding")

    def test_exact_duplicates_are_removed(self):
        raw = self.raw("ENST00000000004")
        transcripts = _build_transcripts([raw, dict(raw)], {})
        self.assertEqual(len(transcripts), 1)

    def test_mane_select_is_preserved(self):
        transcripts = _build_transcripts(
            [self.raw("ENST00000000005", mane_select="NM_000001.1", canonical=1)], {}
        )
        self.assertEqual(transcripts[0]["mane_select"], "NM_000001.1")


class CandidateRsidTests(unittest.TestCase):
    def test_input_rsid_wins(self):
        self.assertEqual(_candidate_rsid({"input": "rs123"}), "rs123")

    def test_colocated_rsid(self):
        result = {
            "input": "1 100 100 A/G",
            "colocated_variants": [
                {"id": "COSV1"},
                {"id": "rs999"},
            ],
        }
        self.assertEqual(_candidate_rsid(result), "rs999")

    def test_no_rsid(self):
        self.assertIsNone(_candidate_rsid({"input": "1 100 100 A/G"}))


class FlagTests(unittest.TestCase):
    def test_assembly_mismatch_is_an_error(self):
        flags = _flags_for(
            "GRCh38",
            {"assembly_name": "GRCh37", "transcript_consequences": [{"transcript_id": "T"}]},
            [{"transcript_id": "T"}],
            [],
            "ensembl",
            {"bucket": "vus"},
        )
        self.assertEqual(flags[0]["code"], "assembly_mismatch")
        self.assertEqual(flags[0]["severity"], "error")

    def test_empty_transcripts_intergenic_warning(self):
        flags = _flags_for(
            "GRCh38",
            {"intergenic_consequences": [{"impact": "MODIFIER"}]},
            [],
            [],
            "not_returned",
            {"bucket": "vus"},
        )
        codes = [flag["code"] for flag in flags]
        self.assertIn("intergenic", codes)
        self.assertIn("canonical_not_returned", codes)

    def test_empty_transcripts_without_intergenic(self):
        flags = _flags_for("GRCh38", {}, [], [], "not_returned", {"bucket": "vus"})
        codes = [flag["code"] for flag in flags]
        self.assertIn("no_transcripts", codes)

    def test_multi_allelic_flag(self):
        flags = _flags_for(
            "GRCh38",
            {"allele_string": "A/G/T"},
            [{"transcript_id": "T"}],
            ["G", "T"],
            "ensembl",
            {"bucket": "vus"},
        )
        self.assertIn("multi_allelic", [flag["code"] for flag in flags])

    def test_missing_clinvar_flag(self):
        flags = _flags_for("GRCh38", {}, [], [], "not_returned", {"bucket": "unknown"})
        self.assertIn("clinvar_missing", [flag["code"] for flag in flags])


class EvidenceGapTests(unittest.TestCase):
    def test_missing_frequency_is_reported(self):
        gaps = build_evidence_gaps(
            {
                "frequency": {"primary": None, "rarity": "unknown"},
                "clinvar": {"review_status": "", "review_label": "No ClinVar record"},
                "canonical_transcript_data": {},
            }
        )
        frequency = next(item for item in gaps["items"] if item["key"] == "population_frequency")
        self.assertEqual(frequency["status"], "missing")
        self.assertEqual(gaps["total"], 7)
        self.assertGreater(gaps["missing_count"], 0)

    def test_available_frequency_and_review(self):
        gaps = build_evidence_gaps(
            {
                "frequency": {"primary": 0.001, "rarity": "rare"},
                "clinvar": {
                    "review_status": "reviewed by expert panel",
                    "review_label": "Reviewed by expert panel",
                },
                "canonical_transcript_data": {
                    "sift_prediction": "deleterious",
                    "sift_score": 0,
                    "polyphen_prediction": "probably_damaging",
                    "polyphen_score": 0.99,
                },
            }
        )
        statuses = {item["key"]: item["status"] for item in gaps["items"]}
        self.assertEqual(statuses["population_frequency"], "available")
        self.assertEqual(statuses["clinvar_review"], "available")
        self.assertEqual(statuses["in_silico"], "available")
        self.assertEqual(statuses["segregation"], "not_assessed")

    def test_summarize_buckets(self):
        variants = [
            {"clinvar": {"bucket": "pathogenic"}},
            {"clinvar": {"bucket": "vus"}},
            {"clinvar": {"bucket": "vus"}},
            {"clinvar": {"bucket": "unknown"}},
        ]
        summary = summarize(variants)
        self.assertEqual(summary["total"], 4)
        self.assertEqual(summary["pathogenic"], 1)
        self.assertEqual(summary["vus"], 2)
        self.assertEqual(summary["unknown"], 1)


if __name__ == "__main__":
    unittest.main()
