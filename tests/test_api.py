import os
import unittest

from app import app
from cvt.triage import run_triage


class ApiTests(unittest.TestCase):
    def setUp(self):
        self.client = app.test_client()

    def test_health(self):
        response = self.client.get("/api/health")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json()["status"], "ok")

    def test_meta_exposes_assemblies_and_presets(self):
        response = self.client.get("/api/meta")
        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        self.assertEqual([item["id"] for item in payload["assemblies"]], ["GRCh38", "GRCh37"])
        self.assertGreaterEqual(len(payload["presets"]), 2)
        mixed = next(item for item in payload["presets"] if item["id"] == "mixed")
        self.assertEqual(
            mixed["variants"],
            ["rs113993960", "rs397508023", "rs1801133", "rs28934578"],
        )
        self.assertEqual(payload["max_variants"], 200)
        self.assertIn("disclaimer", payload)
        self.assertIn("privacy_note", payload)
        self.assertTrue(payload["about_sections"])

    def test_index_is_served_with_security_headers(self):
        response = self.client.get("/")
        self.assertEqual(response.status_code, 200)
        self.assertIn("Clinical Variant Triage", response.get_data(as_text=True))
        self.assertEqual(response.headers["X-Content-Type-Options"], "nosniff")
        self.assertIn("default-src 'self'", response.headers["Content-Security-Policy"])

    def test_invalid_assembly_is_rejected(self):
        response = self.client.post(
            "/api/triage", json={"assembly": "GRCh99", "input": "rs113993960"}
        )
        self.assertEqual(response.status_code, 400)
        self.assertIn("Unsupported assembly", response.get_json()["error"])

    def test_missing_json_body_is_rejected(self):
        response = self.client.post("/api/triage", data="not json")
        self.assertEqual(response.status_code, 400)

    def test_empty_input_is_rejected(self):
        response = self.client.post("/api/triage", json={"assembly": "GRCh38", "input": ""})
        self.assertEqual(response.status_code, 400)

    def test_unparseable_input_returns_errors_without_upstream_calls(self):
        response = self.client.post(
            "/api/triage", json={"assembly": "GRCh38", "input": "not-a-variant"}
        )
        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        self.assertEqual(payload["summary"]["total"], 0)
        self.assertEqual(len(payload["errors"]), 1)
        self.assertIn("Unrecognised input", payload["errors"][0]["message"])


@unittest.skipUnless(
    os.environ.get("CVT_LIVE_TESTS") == "1",
    "Set CVT_LIVE_TESTS=1 to run live Ensembl/ClinVar integration tests",
)
class LiveIntegrationTests(unittest.TestCase):
    def test_cftr_f508del_is_pathogenic(self):
        result = run_triage("GRCh38", "rs113993960")
        self.assertEqual(result["summary"]["total"], 1)
        variant = result["variants"][0]
        self.assertEqual(variant["primary_gene"], "CFTR")
        self.assertEqual(variant["clinvar"]["badge"], "PATHOGENIC")
        self.assertTrue(variant["transcripts"])
        self.assertTrue(variant["canonical_transcript"].startswith("ENST"))

    def test_assembly_mismatch_is_rejected_before_network(self):
        result = run_triage("GRCh37", "NC_000017.11:7675087:C:T")
        self.assertEqual(result["summary"]["total"], 0)
        self.assertEqual(result["summary"]["failed"], 1)


if __name__ == "__main__":
    unittest.main()
