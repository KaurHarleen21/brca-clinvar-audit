import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

from scripts.collect_pilot_submissions import (
    get_rcv_accession,
    extract_scv_submissions,
    retrieve_records,
)


class TestCollection(unittest.TestCase):

    def test_rcv_accession(self):
        xml = """
        <ClinVarSet>
            <ReferenceClinVarAssertion>
                <ClinVarAccession
                    Type="RCV"
                    Acc="RCV000123"
                    Version="2"
                />
            </ReferenceClinVarAssertion>
        </ClinVarSet>
        """

        root = ET.fromstring(xml)

        self.assertEqual(
            get_rcv_accession(root),
            ("RCV000123", "2")
        )

    def test_rejects_non_rcv_accession(self):
        xml = """
        <ClinVarSet>
            <ReferenceClinVarAssertion>
                <ClinVarAccession
                    Type="SCV"
                    Acc="SCV000123"
                    Version="1"
                />
            </ReferenceClinVarAssertion>
        </ClinVarSet>
        """

        root = ET.fromstring(xml)

        self.assertEqual(
            get_rcv_accession(root),
            ("", "")
        )

    def test_extracts_germline_classification(self):
        xml = """
        <ClinVarSet>
            <ClinVarAssertion>
                <ClinVarAccession
                    Type="SCV"
                    Acc="SCV000123"
                    Version="1"
                />
                <Classification DateLastEvaluated="2025-03-01">
                    <GermlineClassification>
                        <Description>Pathogenic</Description>
                    </GermlineClassification>
                    <ReviewStatus>
                        criteria provided, single submitter
                    </ReviewStatus>
                </Classification>
            </ClinVarAssertion>

            <ClinVarAssertion>
                <ClinVarAccession
                    Type="SCV"
                    Acc="SCV000456"
                    Version="1"
                />
                <Classification>
                    <SomaticClinicalImpact>
                        <Description>Tier I</Description>
                    </SomaticClinicalImpact>
                </Classification>
            </ClinVarAssertion>
        </ClinVarSet>
        """

        root = ET.fromstring(xml)

        submissions, total, without_germline = (
            extract_scv_submissions(root)
        )

        self.assertEqual(total, 2)
        self.assertEqual(without_germline, 1)
        self.assertEqual(len(submissions), 2)

        self.assertEqual(
            submissions[0]["classification"],
            "Pathogenic"
        )

        self.assertEqual(
            submissions[0]["scv_accession"],
            "SCV000123.1"
        )

        self.assertEqual(
            submissions[0]["classification_status"],
            "classification_present"
        )

        self.assertEqual(
            submissions[0]["review_status"],
            "criteria provided, single submitter"
        )

        self.assertEqual(
            submissions[1]["classification_status"],
            "no_germline_classification"
        )

    def test_missing_record_retry_is_bounded(self):
        empty_response = ET.fromstring(
            "<ClinVarResult />"
        )

        with patch(
            "scripts.collect_pilot_submissions.fetch_batch",
            return_value=empty_response
        ) as mocked_fetch:

            records, errors = retrieve_records(
                ["RCV000123"]
            )

        self.assertEqual(records, {})
        self.assertIn("RCV000123", errors)

        # One batch request and one individual retry.
        self.assertEqual(mocked_fetch.call_count, 2)


if __name__ == "__main__":
    unittest.main()
