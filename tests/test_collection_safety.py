import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import collect_pilot_submissions as collector


class TestCollectorSafety(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / "repo"
        self.root.mkdir()
        self.processed = self.root / "data" / "processed"
        self.raw = self.root / "data" / "raw"
        self.xml_dir = self.raw / "rcv_records_sample"
        self.processed.mkdir(parents=True)
        self.xml_dir.mkdir(parents=True)

        self.paths = {
            "PROJECT_DIR": self.root,
            "PROCESSED_DIR": self.processed,
            "RCV_DIR": self.xml_dir,
            "RELATIONSHIP_FILE": self.processed / "brca_vcv_rcv_links.csv",
            "SUBMISSION_FILE": self.processed / "brca_scv_submissions.csv",
            "ASSERTION_INVENTORY_FILE": self.processed / "brca_scv_assertion_inventory.csv",
            "SUMMARY_FILE": self.processed / "brca_rcv_collection_log.csv",
        }
        self.patcher = patch.multiple(collector, **self.paths)
        self.patcher.start()
        self.addCleanup(self.patcher.stop)

    def tearDown(self):
        self.temp.cleanup()

    def _create_existing_outputs(self):
        for key in (
            "RELATIONSHIP_FILE", "SUBMISSION_FILE",
            "ASSERTION_INVENTORY_FILE", "SUMMARY_FILE"
        ):
            self.paths[key].write_text("original\n", encoding="utf-8")
        (self.xml_dir / "rcv0000001.xml").write_text(
            "<ClinVarSet><ReferenceClinVarAssertion><ClinVarAccession Type='RCV' Acc='RCV0000001' Version='1'/></ReferenceClinVarAssertion></ClinVarSet>",
            encoding="utf-8",
        )

    def _make_stage(self):
        stage = self.root / "stage"
        processed = stage / "processed"
        xml = stage / "rcv_records_sample"
        processed.mkdir(parents=True)
        xml.mkdir()
        for key in (
            "RELATIONSHIP_FILE", "SUBMISSION_FILE",
            "ASSERTION_INVENTORY_FILE", "SUMMARY_FILE"
        ):
            (processed / self.paths[key].name).write_text(
                "replacement\n", encoding="utf-8"
            )
        (xml / "rcv0000001.xml").write_text(
            "<ClinVarSet><ReferenceClinVarAssertion><ClinVarAccession Type='RCV' Acc='RCV0000001' Version='2'/></ReferenceClinVarAssertion></ClinVarSet>",
            encoding="utf-8",
        )
        return stage

    def test_refuses_existing_outputs_without_explicit_flag(self):
        self._create_existing_outputs()
        with self.assertRaises(collector.CollectionError):
            collector.require_safe_output_policy(False)

    def test_allows_existing_outputs_with_explicit_flag(self):
        self._create_existing_outputs()
        collector.require_safe_output_policy(True)

    def test_write_csv_creates_expected_content(self):
        path = self.processed / "test.csv"
        collector.write_csv(path, ["a", "b"], [{"a": "1", "b": "two"}])
        with path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows, [{"a": "1", "b": "two"}])
        self.assertEqual(list(self.processed.glob(".test.csv.*.tmp")), [])

    def test_validate_collection_accepts_consistent_single_rcv(self):
        rcv = "RCV0000001"
        records = {rcv: (object(), rcv, "1")}
        summary = [{
            "rcv_accession": rcv,
            "scv_assertions_total": 1,
            "germline_scv_count": 1,
            "scv_without_germline_classification_count": 0,
            "retrieval_status": "retrieved",
        }]
        inventory = [{
            "rcv_accession": rcv,
            "scv_accession": "SCV0000001.1",
            "classification_type": "germline",
            "classification_status": "classification_present",
        }]
        submissions = [{
            "rcv_accession": rcv,
            "scv_accession": "SCV0000001.1",
        }]
        collector.validate_collection([rcv], records, summary, inventory, submissions)

    def test_validate_collection_rejects_missing_rcv(self):
        with self.assertRaises(collector.CollectionError):
            collector.validate_collection(["RCV0000001"], {}, [], [], [])

    def test_validate_collection_rejects_inventory_submission_mismatch(self):
        rcv = "RCV0000001"
        records = {rcv: (object(), rcv, "1")}
        summary = [{
            "rcv_accession": rcv,
            "scv_assertions_total": 1,
            "germline_scv_count": 1,
            "scv_without_germline_classification_count": 0,
            "retrieval_status": "retrieved",
        }]
        inventory = [{
            "rcv_accession": rcv,
            "scv_accession": "SCV0000001.1",
            "classification_type": "germline",
            "classification_status": "classification_present",
        }]
        submissions = [{
            "rcv_accession": rcv,
            "scv_accession": "SCV0000002.1",
        }]
        with self.assertRaises(collector.CollectionError):
            collector.validate_collection([rcv], records, summary, inventory, submissions)

    def test_backup_copies_and_verifies_existing_outputs(self):
        self._create_existing_outputs()
        backup = collector.create_verified_backup()
        self.assertIsNotNone(backup)
        self.assertTrue((backup / "backup_manifest.csv").is_file())
        original = backup / "original" / "data" / "processed" / "brca_vcv_rcv_links.csv"
        self.assertEqual(original.read_text(encoding="utf-8"), "original\n")
        copied_xml = backup / "original" / "data" / "raw" / "rcv_records_sample" / "rcv0000001.xml"
        self.assertTrue(copied_xml.is_file())

    def test_install_rolls_back_when_a_csv_replace_fails(self):
        self._create_existing_outputs()
        stage = self._make_stage()
        backup = collector.create_verified_backup()
        old_csv_text = {
            key: self.paths[key].read_text(encoding="utf-8")
            for key in (
                "RELATIONSHIP_FILE", "SUBMISSION_FILE",
                "ASSERTION_INVENTORY_FILE", "SUMMARY_FILE"
            )
        }
        original_os_replace = collector.os.replace
        submission_destination = self.paths["SUBMISSION_FILE"]

        def fail_on_submission(src, dst):
            if Path(dst) == submission_destination:
                raise OSError("simulated replacement failure")
            return original_os_replace(src, dst)

        with patch.object(collector.os, "replace", side_effect=fail_on_submission):
            with self.assertRaises(collector.CollectionError):
                collector.install_staged_outputs(stage, backup)

        for key, expected in old_csv_text.items():
            self.assertEqual(self.paths[key].read_text(encoding="utf-8"), expected)

        xml = self.xml_dir / "rcv0000001.xml"
        self.assertIn("Version='1'", xml.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
