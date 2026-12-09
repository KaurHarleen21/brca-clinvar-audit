import argparse
import csv
import os
from collections import Counter
from pathlib import Path

import xml.etree.ElementTree as ET

try:
    from .collect_pilot_submissions import (
        extract_scv_submissions,
        extract_rcv_information,
        get_rcv_accession,
    )
except ImportError:
    from collect_pilot_submissions import (
        extract_scv_submissions,
        extract_rcv_information,
        get_rcv_accession,
    )


ROOT = Path(__file__).resolve().parents[1]

XML_DIR = ROOT / "data" / "raw" / "rcv_records_sample"

RELATIONSHIP_FILE = (
    ROOT / "data" / "processed" / "brca_vcv_rcv_links.csv"
)

SUBMISSION_FILE = (
    ROOT / "data" / "processed" / "brca_scv_submissions.csv"
)

DEFAULT_OUTPUT = (
    ROOT / "data" / "processed"
    / "brca_scv_assertion_inventory.csv"
)

EXPECTED_XML_FILES = 1836
EXPECTED_ASSERTIONS = 2723
EXPECTED_GERMLINE = 2598
EXPECTED_NON_GERMLINE = 125

EXPECTED_TYPES = {
    "germline": 2598,
    "none": 117,
    "oncogenicity": 2,
    "somatic_clinical_impact": 6,
}

OUTPUT_COLUMNS = [
    "gene",
    "vcv",
    "variant",
    "rcv_accession",
    "rcv_accession_version",
    "scv_accession",
    "submitter_id",
    "submitter_category",
    "submitter_type",
    "classification_type",
    "classification",
    "classification_status",
    "review_status",
    "evaluation_date",
    "aggregate_classification",
    "aggregate_review_status",
]

COMPARISON_FIELDS = [
    "gene",
    "vcv",
    "variant",
    "rcv_accession",
    "rcv_accession_version",
    "scv_accession",
    "submitter_id",
    "submitter_category",
    "submitter_type",
    "classification",
    "review_status",
    "evaluation_date",
    "aggregate_classification",
    "aggregate_review_status",
]


def read_csv(path):
    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as file:
        return list(csv.DictReader(file))


def load_relationships():
    rows = read_csv(RELATIONSHIP_FILE)

    required = {
        "gene",
        "vcv",
        "variant",
        "rcv_accession",
    }

    if not rows:
        raise ValueError("Relationship file is empty.")

    if not required.issubset(rows[0]):
        raise ValueError(
            f"Relationship file missing columns: "
            f"{required - set(rows[0])}"
        )

    relationships = {}

    for row in rows:
        rcv = row["rcv_accession"].strip().upper()

        if not rcv:
            raise ValueError("Empty RCV accession found.")

        if rcv in relationships:
            raise ValueError(f"Duplicate RCV relationship: {rcv}")

        if row["gene"] not in {"BRCA1", "BRCA2"}:
            raise ValueError(f"Unexpected gene: {row['gene']}")

        for field in ["vcv", "variant"]:
            if not row[field].strip():
                raise ValueError(
                    f"Missing {field} for {rcv}"
                )

        relationships[rcv] = row

    if len(relationships) != EXPECTED_XML_FILES:
        raise ValueError(
            f"Expected {EXPECTED_XML_FILES} relationships, "
            f"found {len(relationships)}"
        )

    return relationships


def load_xml_files():
    if not XML_DIR.exists():
        raise FileNotFoundError(XML_DIR)

    files = {}

    for path in XML_DIR.glob("*.xml"):
        rcv = path.stem.upper()

        if rcv in files:
            raise ValueError(f"Duplicate XML RCV: {rcv}")

        files[rcv] = path

    if len(files) != EXPECTED_XML_FILES:
        raise ValueError(
            f"Expected {EXPECTED_XML_FILES} XML files, "
            f"found {len(files)}"
        )

    return files


def build_inventory():
    print("Loading relationship mappings...")

    relationships = load_relationships()
    xml_files = load_xml_files()

    if set(relationships) != set(xml_files):
        raise ValueError(
            "XML RCV accessions and relationship accessions differ."
        )

    print("Relationship records:", len(relationships))
    print("XML files:", len(xml_files))

    existing_rows = read_csv(SUBMISSION_FILE)

    if len(existing_rows) != EXPECTED_GERMLINE:
        raise ValueError(
            f"Expected {EXPECTED_GERMLINE} existing germline rows, "
            f"found {len(existing_rows)}"
        )

    existing_germline = {}

    for row in existing_rows:
        key = (
            row["rcv_accession"].split(".")[0].upper(),
            row["scv_accession"].strip()
        )

        if key in existing_germline:
            raise ValueError(
                f"Duplicate existing germline submission: {key}"
            )

        existing_germline[key] = row

    inventory_rows = []

    type_counts = Counter()

    seen_pairs = set()

    total_assertions = 0
    germline_count = 0
    without_germline_count = 0

    for index, rcv in enumerate(sorted(xml_files), start=1):

        if index % 200 == 0:
            print(f"Processed {index}/{len(xml_files)} RCV files")

        xml_path = xml_files[rcv]
        root = ET.parse(xml_path).getroot()

        accession, version = get_rcv_accession(root)

        if accession.upper() != rcv:
            raise ValueError(
                f"RCV accession mismatch in {xml_path.name}"
            )

        relationship = relationships[rcv]

        submissions, total, without_germline = (
            extract_scv_submissions(root)
        )

        total_assertions += total
        without_germline_count += without_germline

        aggregate_classification, aggregate_status = (
            extract_rcv_information(root)
        )

        versioned_rcv = (
            f"{accession}.{version}"
            if version else accession
        )

        for submission in submissions:

            classification_type = submission["classification_type"]

            type_counts[classification_type] += 1

            if classification_type == "germline":
                germline_count += 1

            key = (
                rcv,
                submission["scv_accession"]
            )

            if key in seen_pairs:
                raise ValueError(
                    f"Duplicate RCV-SCV pair: {key}"
                )

            seen_pairs.add(key)

            inventory_rows.append({

                "gene": relationship["gene"],
                "vcv": relationship["vcv"],
                "variant": relationship["variant"],

                "rcv_accession": rcv,
                "rcv_accession_version": versioned_rcv,

                **submission,

                "aggregate_classification": aggregate_classification,
                "aggregate_review_status": aggregate_status,

            })

    print("\nChecking assertion counts...")

    if total_assertions != EXPECTED_ASSERTIONS:
        raise ValueError(
            f"Expected {EXPECTED_ASSERTIONS} assertions, "
            f"found {total_assertions}"
        )

    if len(inventory_rows) != EXPECTED_ASSERTIONS:
        raise ValueError(
            f"Expected {EXPECTED_ASSERTIONS} inventory rows, "
            f"found {len(inventory_rows)}"
        )

    if germline_count != EXPECTED_GERMLINE:
        raise ValueError("Germline assertion count mismatch.")

    if without_germline_count != EXPECTED_NON_GERMLINE:
        raise ValueError("Non-germline assertion count mismatch.")

    if type_counts != Counter(EXPECTED_TYPES):
        raise ValueError(
            f"Classification type mismatch: {dict(type_counts)}"
        )

    print("Classification types:", dict(type_counts))

    print("\nComparing against existing germline CSV...")

    reconstructed = {}

    for row in inventory_rows:
        if row["classification_type"] == "germline":

            key = (
                row["rcv_accession"],
                row["scv_accession"]
            )

            reconstructed[key] = row

    if set(reconstructed) != set(existing_germline):
        raise ValueError(
            "Reconstructed germline accessions do not match "
            "the existing analysis dataset."
        )

    mismatches = []

    for key, new_row in reconstructed.items():
        old_row = existing_germline[key]

        for field in COMPARISON_FIELDS:
            if (old_row[field] or "").strip() != (
                new_row[field] or ""
            ).strip():

                mismatches.append((key, field))

    if mismatches:
        raise ValueError(
            f"Germline field mismatches found: {len(mismatches)}. "
            f"Examples: {mismatches[:5]}"
        )

    print("Germline records matched:", len(reconstructed))
    print("Field mismatches: 0")

    return inventory_rows


def write_inventory(output_path, rows, overwrite=False):

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Output already exists: {output_path}. "
            "Use --overwrite only after inspecting the existing file."
        )

    temporary = output_path.with_name(
        output_path.name + ".tmp"
    )

    if temporary.exists():
        raise FileExistsError(
            f"Temporary file already exists: {temporary}"
        )

    try:
        with temporary.open(
            "x",
            encoding="utf-8",
            newline=""
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=OUTPUT_COLUMNS
            )

            writer.writeheader()
            writer.writerows(rows)

        with temporary.open(
            encoding="utf-8-sig",
            newline=""
        ) as file:

            reader = csv.DictReader(file)

            if reader.fieldnames != OUTPUT_COLUMNS:
                raise ValueError("Output columns failed validation.")

            written_rows = list(reader)

        if len(written_rows) != EXPECTED_ASSERTIONS:
            raise ValueError("Written row count failed validation.")

        if output_path.exists() and not overwrite:
            raise FileExistsError(
                f"Output appeared during writing: {output_path}"
            )

        os.replace(temporary, output_path)

    except Exception:
        if temporary.exists():
            temporary.unlink()
        raise

    print("\nInventory successfully written:")
    print(output_path)
    print("Rows:", len(written_rows))


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Rebuild the complete BRCA ClinVar SCV assertion "
            "inventory from archived XML records."
        )
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Output CSV path."
    )

    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow replacing an existing output file."
    )

    args = parser.parse_args()

    rows = build_inventory()

    write_inventory(
        args.output,
        rows,
        overwrite=args.overwrite
    )

    print("\nASSERTION INVENTORY BUILD COMPLETE")


if __name__ == "__main__":
    main()
