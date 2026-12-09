import subprocess
import sys
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(0, str(ROOT))

from scripts.validate_xml_extraction import (
    clean,
    get_tag,
    read_scv
)


class TestXMLExtraction(unittest.TestCase):

    def test_clean_text(self):
        self.assertEqual(
            clean("  Pathogenic   "),
            "pathogenic"
        )

    def test_read_scv(self):
        xml = """
        <ClinVarAssertion>
            <ClinVarAccession
                Type="SCV"
                Acc="SCV000123"
                Version="1"
            />
            <Classification DateLastEvaluated="2025-03-01">
                <GermlineClassification>
                    Pathogenic
                </GermlineClassification>
                <ReviewStatus>
                    criteria provided, single submitter
                </ReviewStatus>
            </Classification>
        </ClinVarAssertion>
        """

        assertion = ET.fromstring(xml)

        accession, classification, review, date = read_scv(assertion)

        self.assertEqual(accession, "SCV000123.1")
        self.assertEqual(classification, "Pathogenic")
        self.assertEqual(review, "criteria provided, single submitter")
        self.assertEqual(date, "2025-03-01")

    def test_xml_tag(self):
        element = ET.fromstring("<GermlineClassification/>")

        self.assertEqual(
            get_tag(element),
            "GermlineClassification"
        )


class TestFullDatasetValidation(unittest.TestCase):

    def test_complete_dataset(self):
        script = ROOT / "scripts" / "validate_xml_extraction.py"

        result = subprocess.run(
            [sys.executable, str(script)],
            cwd=ROOT,
            capture_output=True,
            text=True
        )

        self.assertEqual(
            result.returncode,
            0,
            msg=result.stdout + result.stderr
        )

        self.assertIn("XML files found: 1836", result.stdout)
        self.assertIn("Extracted SCV submissions: 2598", result.stdout)
        self.assertIn("VALIDATION STATUS: PASSED", result.stdout)


if __name__ == "__main__":
    unittest.main()