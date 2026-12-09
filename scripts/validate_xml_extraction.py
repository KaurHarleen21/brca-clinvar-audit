import csv
from collections import Counter
from pathlib import Path
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]

XML_DIR = ROOT / "data" / "raw" / "rcv_records_sample"
CSV_FILE = ROOT / "data" / "processed" / "brca_scv_submissions.csv"

REPORT_DIR = ROOT / "reports"
REPORT_FILE = REPORT_DIR / "xml_extraction_validation.txt"

EXPECTED_XML_FILES = 1836


def get_tag(element):
    return element.tag.split("}")[-1]


def clean(value):
    return " ".join((value or "").split()).casefold()


def read_scv(assertion):
    accession = ""
    classification = ""
    review_status = ""
    evaluation_date = ""

    for item in assertion.iter():
        if (
            get_tag(item) == "ClinVarAccession"
            and item.get("Type") == "SCV"
        ):
            accession = item.get("Acc", "")
            version = item.get("Version", "")

            if version:
                accession += "." + version

            break

    for element in assertion.iter():
        if get_tag(element) == "Classification":

            evaluation_date = element.get(
                "DateLastEvaluated", ""
            )

            for child in element.iter():

                if get_tag(child) == "GermlineClassification":
                    classification = (child.text or "").strip()

                elif get_tag(child) == "ReviewStatus":
                    review_status = (child.text or "").strip()

            break

    return accession, classification, review_status, evaluation_date


def load_submissions():
    if not CSV_FILE.exists():
        raise FileNotFoundError(CSV_FILE)

    with CSV_FILE.open(
        encoding="utf-8-sig",
        newline=""
    ) as file:

        reader = csv.DictReader(file)
        rows = list(reader)
        columns = reader.fieldnames or []

    rcv_column = (
        "rcv_accession" if "rcv_accession" in columns else "rcv"
    )

    scv_column = (
        "scv_accession" if "scv_accession" in columns else "scv"
    )

    required = {
        rcv_column,
        scv_column,
        "classification",
        "review_status",
        "evaluation_date"
    }

    if not required.issubset(columns):
        raise ValueError(
            f"Missing CSV columns: {required - set(columns)}"
        )

    return rows, rcv_column, scv_column


def validate():
    submissions, rcv_column, scv_column = load_submissions()

    xml_records = {}

    xml_errors = []
    rcv_errors = []
    duplicate_xml_scvs = 0

    files = sorted(XML_DIR.glob("*.xml"))

    for path in files:

        try:
            root = ET.parse(path).getroot()

            rcv_ids = {
                item.get("Acc", "").upper()
                for item in root.iter()
                if (
                    get_tag(item) == "ClinVarAccession"
                    and item.get("Type") == "RCV"
                )
            }

            if path.stem.upper() not in rcv_ids:
                rcv_errors.append(path.name)

            records = {}

            for assertion in root.iter():

                if get_tag(assertion) != "ClinVarAssertion":
                    continue

                accession, classification, review, date = (
                    read_scv(assertion)
                )

                if not accession:
                    continue

                if accession in records:
                    duplicate_xml_scvs += 1

                records[accession] = {
                    "classification": classification,
                    "review_status": review,
                    "evaluation_date": date
                }

            xml_records[path.stem.upper()] = records

        except Exception as error:
            xml_errors.append(
                f"{path.name}: {error}"
            )

    missing_scvs = []
    classification_mismatches = []
    review_mismatches = []
    date_mismatches = []

    seen_pairs = Counter()
    checked_dates = 0

    for row in submissions:

        rcv = row[rcv_column].split(".")[0].upper()
        scv = row[scv_column].strip()

        seen_pairs[(rcv, scv)] += 1

        original = xml_records.get(rcv, {}).get(scv)

        if original is None:
            missing_scvs.append((rcv, scv))
            continue

        if clean(row["classification"]) != clean(
            original["classification"]
        ):
            classification_mismatches.append((rcv, scv))

        if clean(row["review_status"]) != clean(
            original["review_status"]
        ):
            review_mismatches.append((rcv, scv))

        date = row["evaluation_date"].strip()

        if date:
            checked_dates += 1

            if date != original["evaluation_date"].strip():
                date_mismatches.append((rcv, scv))

    duplicate_csv_pairs = sum(
        count - 1
        for count in seen_pairs.values()
        if count > 1
    )

    missing_dates = sum(
        not row["evaluation_date"].strip()
        for row in submissions
    )

    results = [
        "BRCA ClinVar Audit — XML Extraction Validation",
        "=" * 55,
        "",
        "XML VALIDATION",
        f"XML files found: {len(files)}",
        f"XML files parsed: {len(xml_records)}",
        f"XML parsing failures: {len(xml_errors)}",
        f"RCV accession mismatches: {len(rcv_errors)}",
        f"Duplicate SCVs within XML: {duplicate_xml_scvs}",
        "",
        "SCV VALIDATION",
        f"Extracted SCV submissions: {len(submissions)}",
        f"Missing SCVs in original XML: {len(missing_scvs)}",
        f"Duplicate CSV RCV-SCV pairs: {duplicate_csv_pairs}",
        "",
        "FIELD COMPARISON",
        f"Classification mismatches: {len(classification_mismatches)}",
        f"Review-status mismatches: {len(review_mismatches)}",
        f"Evaluation dates checked: {checked_dates}",
        f"Evaluation-date mismatches: {len(date_mismatches)}",
        f"Missing evaluation dates: {missing_dates}",
        ""
    ]

    problems = (
        len(files) != EXPECTED_XML_FILES
        or len(xml_records) != EXPECTED_XML_FILES
        or len(xml_errors) > 0
        or len(rcv_errors) > 0
        or duplicate_xml_scvs > 0
        or len(missing_scvs) > 0
        or duplicate_csv_pairs > 0
        or len(classification_mismatches) > 0
        or len(review_mismatches) > 0
        or len(date_mismatches) > 0
    )

    results.append(
        "VALIDATION STATUS: "
        + ("CHECK REQUIRED" if problems else "PASSED")
    )

    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    REPORT_FILE.write_text(
        "\n".join(results),
        encoding="utf-8"
    )

    print("\n".join(results))
    print("\nReport saved:", REPORT_FILE)

    if problems:
        raise SystemExit(1)


def main():
    validate()


if __name__ == "__main__":
    main()