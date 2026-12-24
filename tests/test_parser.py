import unittest

from cvt.ensembl import quote_segment
from cvt.parser import InputError, parse_inputs, parse_one


def rejected(text, assembly="GRCh38"):
    return parse_inputs(text, assembly).rejected


class ParserTests(unittest.TestCase):
    def test_rsid_is_lowercased(self):
        parsed = parse_one("RS113993960", "GRCh38")
        self.assertEqual(parsed.kind, "rsid")
        self.assertEqual(parsed.api_value, "rs113993960")
        self.assertIsNone(parsed.error)

    def test_coding_hgvs(self):
        parsed = parse_one("NM_000492.3:c.1521_1523del", "GRCh38")
        self.assertEqual(parsed.kind, "hgvs")
        self.assertEqual(parsed.api_value, "NM_000492.3:c.1521_1523del")
        self.assertIsNone(parsed.error)

    def test_hgvs_greater_than_is_percent_encoded_for_urls(self):
        self.assertEqual(
            quote_segment("NM_000001.1:c.10A>G"), "NM_000001.1%3Ac.10A%3EG"
        )

    def test_spdi_becomes_region(self):
        parsed = parse_one("NC_000017.11:7675087:C:T", "GRCh38")
        self.assertEqual(parsed.kind, "spdi")
        self.assertEqual(parsed.api_value, "17 7675088 7675088 C/T")
        self.assertEqual(parsed.chrom, "17")
        self.assertIsNone(parsed.error)

    def test_spdi_assembly_mismatch_is_rejected(self):
        errors = rejected("NC_000017.11:7675087:C:T", "GRCh37")
        self.assertEqual(len(errors), 1)
        self.assertIn("GRCh38 accession", errors[0].error)
        self.assertIn("never converted", errors[0].error)

    def test_mitochondrial_accession_is_allowed_on_both_assemblies(self):
        parsed = parse_one("NC_012920.1:1000:A:G", "GRCh37")
        self.assertEqual(parsed.kind, "spdi")
        self.assertIsNone(parsed.error)

    def test_vcf_with_rsid(self):
        parsed = parse_one("7 117559591 rs113993960 TCTT T", "GRCh38")
        self.assertEqual(parsed.kind, "vcf")
        self.assertEqual(parsed.api_value, "7 117559591 117559594 TCTT/T")
        self.assertIsNone(parsed.error)

    def test_vcf_without_id(self):
        parsed = parse_one("7 117559591 . TCTT T", "GRCh38")
        self.assertEqual(parsed.api_value, "7 117559591 117559594 TCTT/T")
        self.assertIsNone(parsed.error)

    def test_vcf_symbolic_alt_is_rejected(self):
        errors = rejected("7 100 . A <DEL>", "GRCh38")
        self.assertEqual(len(errors), 1)
        self.assertIn("Symbolic", errors[0].error)

    def test_vcf_dash_deletion_is_supported(self):
        parsed = parse_one("7 117559591 . TCTT -", "GRCh38")
        self.assertEqual(parsed.api_value, "7 117559591 117559594 TCTT/-")
        self.assertIsNone(parsed.error)

    def test_duplicates_are_removed_and_counted(self):
        result = parse_inputs("rs113993960\nRS113993960\n# comment\n\nrs1801133", "GRCh38")
        self.assertEqual([item.api_value for item in result.items], ["rs113993960", "rs1801133"])
        self.assertEqual(result.duplicates, 1)

    def test_blank_input_is_rejected(self):
        with self.assertRaises(InputError):
            parse_inputs("  \n# only a comment\n", "GRCh38")

    def test_limit_of_200_variants(self):
        text = "\n".join(f"rs{index}" for index in range(1, 202))
        with self.assertRaises(InputError) as context:
            parse_inputs(text, "GRCh38")
        self.assertIn("200", str(context.exception))

    def test_unknown_input_is_reported_not_raised(self):
        result = parse_inputs("not-a-variant", "GRCh38")
        self.assertEqual(result.items, [])
        self.assertEqual(len(result.rejected), 1)
        self.assertIn("Unrecognised input", result.rejected[0].error)


if __name__ == "__main__":
    unittest.main()
