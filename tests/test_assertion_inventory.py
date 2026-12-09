import csv
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from scripts import build_assertion_inventory as builder


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "processed"

INVENTORY_FILE = DATA_DIR / "brca_scv_assertion_inventory.csv"
SUBMISSION_FILE = DATA_DIR / "brca_scv_submissions.csv"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        rows = list(reader)
        return reader.fieldnames, rows


class TestAssertionInventory(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.columns, cls.rows = read_csv(INVENTORY_FILE)
        cls.submission_columns, cls.submissions = read_csv(
            SUBMISSION_FILE
        )

    def test_total_assertion_count(self):
        self.assertEqual(len(self.rows), 2723)

    def test_required_columns(self):
        self.assertEqual(
            self.columns,
            builder.OUTPUT_COLUMNS
        )

    def test_classification_type_counts(self):
        counts = Counter(
            row["classification_type"]
            for row in self.rows
        )

        self.assertEqual(
            counts,
            Counter({
                "germline": 2598,
                "none": 117,
                "oncogenicity": 2,
                "somatic_clinical_impact": 6
            })
        )

    def test_classification_status_counts(self):
        counts = Counter(
            row["classification_status"]
            for row in self.rows
        )

        self.assertEqual(
            counts,
            Counter({
                "classification_present": 2598,
                "no_germline_classification": 125
            })
        )

    def test_unique_rcv_scv_pairs(self):
        pairs = [
            (
                row["rcv_accession"],
                row["scv_accession"]
            )
            for row in self.rows
        ]

        self.assertEqual(len(pairs), len(set(pairs)))

    def test_no_missing_accessions(self):
        for row in self.rows:
            self.assertTrue(row["rcv_accession"])
            self.assertTrue(row["scv_accession"])

    def test_only_expected_genes(self):
        genes = {row["gene"] for row in self.rows}

        self.assertEqual(genes, {"BRCA1", "BRCA2"})

    def test_germline_matches_analysis_dataset(self):

        germline = {
            (
                row["rcv_accession"],
                row["scv_accession"]
            ): row
            for row in self.rows
            if row["classification_type"] == "germline"
        }

        submissions = {
            (
                row["rcv_accession"].split(".")[0],
                row["scv_accession"]
            ): row
            for row in self.submissions
        }

        self.assertEqual(
            set(germline),
            set(submissions)
        )

        for key, inventory_row in germline.items():

            submission_row = submissions[key]

            for field in builder.COMPARISON_FIELDS:

                self.assertEqual(
                    inventory_row[field],
                    submission_row[field],
                    msg=f"Mismatch for {key}, field {field}"
                )


class TestInventoryWriter(unittest.TestCase):

    def sample_row(self):
        return {
            field: ""
            for field in builder.OUTPUT_COLUMNS
        }

    def test_writer_creates_valid_csv(self):

        row = self.sample_row()

        row["gene"] = "BRCA1"
        row["rcv_accession"] = "RCV000123"
        row["scv_accession"] = "SCV000123.1"
        row["classification_type"] = "germline"
        row["classification"] = "Pathogenic"

        with tempfile.TemporaryDirectory() as directory:

            output = Path(directory) / "test_inventory.csv"

            with patch.object(
                builder,
                "EXPECTED_ASSERTIONS",
                1
            ):
                builder.write_inventory(
                    output,
                    [row]
                )

            columns, rows = read_csv(output)

            self.assertEqual(columns, builder.OUTPUT_COLUMNS)
            self.assertEqual(len(rows), 1)
            self.assertEqual(
                rows[0]["classification"],
                "Pathogenic"
            )

    def test_writer_refuses_accidental_overwrite(self):

        with tempfile.TemporaryDirectory() as directory:

            output = Path(directory) / "existing.csv"

            output.write_text(
                "original content",
                encoding="utf-8"
            )

            with self.assertRaises(FileExistsError):
                builder.write_inventory(
                    output,
                    [self.sample_row()]
                )

            self.assertEqual(
                output.read_text(encoding="utf-8"),
                "original content"
            )


if __name__ == "__main__":
    unittest.main()
