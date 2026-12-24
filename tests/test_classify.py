import unittest

from cvt.classify import classify_variant, normalize_category, rarity_label


def record(classification, review_status, accession="VCV000000001", conditions=None):
    return {
        "classification": classification,
        "review_status": review_status,
        "accession": accession,
        "conditions": conditions or [],
    }


class NormalizeCategoryTests(unittest.TestCase):
    def test_pathogenic_combined_string(self):
        self.assertEqual(normalize_category("Pathogenic/Likely pathogenic"), "pathogenic")

    def test_likely_pathogenic(self):
        self.assertEqual(normalize_category("Likely pathogenic"), "likely_pathogenic")

    def test_conflicting(self):
        self.assertEqual(
            normalize_category("Conflicting interpretations of pathogenicity"), "conflicting"
        )

    def test_uncertain(self):
        self.assertEqual(normalize_category("Uncertain significance"), "vus")

    def test_benign(self):
        self.assertEqual(normalize_category("Likely benign"), "likely_benign")

    def test_drug_response_is_other(self):
        self.assertEqual(normalize_category("drug response"), "other")

    def test_not_provided(self):
        self.assertEqual(normalize_category("not provided"), "not_provided")

    def test_empty_is_unknown(self):
        self.assertEqual(normalize_category(None), "unknown")


class ClassifyVariantTests(unittest.TestCase):
    def test_pathogenic_expert_panel(self):
        result = classify_variant(
            [record("Pathogenic", "reviewed by expert panel")], []
        )
        self.assertEqual(result["badge"], "PATHOGENIC")
        self.assertEqual(result["bucket"], "pathogenic")
        self.assertEqual(result["review_label"], "Reviewed by expert panel")

    def test_likely_pathogenic_is_pathogenic_bucket(self):
        result = classify_variant(
            [record("Likely pathogenic", "criteria provided, single submitter")], []
        )
        self.assertEqual(result["badge"], "LIKELY PATHOGENIC")
        self.assertEqual(result["bucket"], "pathogenic")

    def test_vus(self):
        result = classify_variant(
            [record("Uncertain significance", "criteria provided, multiple submitters, no conflicts")],
            [],
        )
        self.assertEqual(result["badge"], "VUS")
        self.assertEqual(result["bucket"], "vus")
        self.assertTrue(result["is_vus"])

    def test_conflicting_is_vus_bucket_but_conflicting_badge(self):
        result = classify_variant(
            [record("Conflicting classifications of pathogenicity", "criteria provided, conflicting classifications")],
            [],
        )
        self.assertEqual(result["badge"], "CONFLICTING")
        self.assertEqual(result["bucket"], "vus")
        self.assertEqual(result["category"], "conflicting")

    def test_benign(self):
        result = classify_variant([record("Benign", "practice guideline")], [])
        self.assertEqual(result["badge"], "BENIGN")
        self.assertEqual(result["bucket"], "benign")

    def test_drug_response_is_other_not_vus(self):
        result = classify_variant([record("drug response", "reviewed by expert panel")], [])
        self.assertEqual(result["badge"], "OTHER")
        self.assertEqual(result["bucket"], "other")

    def test_strongest_review_status_wins(self):
        result = classify_variant(
            [
                record("Pathogenic", "criteria provided, single submitter", accession="VCV1"),
                record("Uncertain significance", "reviewed by expert panel", accession="VCV2"),
            ],
            [],
        )
        self.assertEqual(result["badge"], "VUS")
        self.assertEqual(result["review_status"], "reviewed by expert panel")
        self.assertEqual(result["accessions"], ["VCV2", "VCV1"])
        self.assertTrue(any("different interpretation types" in note for note in result["notes"]))

    def test_ensembl_fallback_has_no_review_status(self):
        result = classify_variant([], ["Uncertain significance"])
        self.assertEqual(result["badge"], "VUS")
        self.assertEqual(result["bucket"], "vus")
        self.assertEqual(result["review_label"], "Review status unavailable")
        self.assertTrue(any("Ensembl" in note for note in result["notes"]))

    def test_no_record_is_unknown_not_benign(self):
        result = classify_variant([], [], clinvar_error="timeout")
        self.assertEqual(result["badge"], "NO CLINVAR")
        self.assertEqual(result["bucket"], "unknown")
        self.assertTrue(any("timeout" in note for note in result["notes"]))


class RarityTests(unittest.TestCase):
    def test_labels(self):
        self.assertEqual(rarity_label(None), "unknown")
        self.assertEqual(rarity_label(0), "absent from gnomAD")
        self.assertEqual(rarity_label(0.00001), "ultra-rare")
        self.assertEqual(rarity_label(0.001), "rare")
        self.assertEqual(rarity_label(0.02), "low frequency")
        self.assertEqual(rarity_label(0.2), "common")


if __name__ == "__main__":
    unittest.main()
