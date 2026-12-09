import argparse
import csv
from collections import Counter
from pathlib import Path
import sys
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]

XML_DIR = ROOT / "data" / "raw" / "rcv_records_sample"
RELATIONSHIP_FILE = ROOT / "data" / "processed" / "brca_vcv_rcv_links.csv"
INVENTORY_FILE = ROOT / "data" / "processed" / "brca_scv_assertion_inventory.csv"
SUBMISSION_FILE = ROOT / "data" / "processed" / "brca_scv_submissions.csv"

DEFAULT_REPORT = ROOT / "reports" / "assertion_inventory_validation.txt"

EXPECTED_XML_FILES = 1836
EXPECTED_ASSERTIONS = 2723
EXPECTED_GERMLINE = 2598

EXPECTED_TYPE_COUNTS = Counter({
    "germline": 2598,
    "none": 117,
    "oncogenicity": 2,
    "somatic_clinical_impact": 6,
})

EXPECTED_STATUS_COUNTS = Counter({
    "classification_present": 2598,
    "no_germline_classification": 125,
})

INVENTORY_FIELDS = [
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

GERMLINE_FIELDS = [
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


def local_name(element):
    return element.tag.split("}")[-1]


def clean_text(value):
    return " ".join((value or "").split())


def first_descendant(parent, target_name):
    if parent is None:
        return None

    for element in parent.iter():
        if local_name(element) == target_name:
            return element

    return None


def classification_value(node):
    """
    Independently extract a classification label.

    Prefer a Description element when present. Otherwise collect
    text while excluding ReviewStatus content.
    """
    if node is None:
        return ""

    description = first_descendant(node, "Description")

    if description is not None:
        return clean_text(" ".join(description.itertext()))

    parts = []

    for element in node.iter():
        if local_name(element) == "ReviewStatus":
            continue

        if element.text and element.text.strip():
            parts.append(element.text.strip())

    return clean_text(" ".join(parts))


def read_csv(path):
    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as handle:
        reader = csv.DictReader(handle)

        if reader.fieldnames is None:
            raise ValueError(f"CSV has no header: {path}")

        rows = list(reader)

    return reader.fieldnames, rows


def load_relationships():
    columns, rows = read_csv(RELATIONSHIP_FILE)

    required = {
        "gene",
        "vcv",
        "variant",
        "rcv_accession",
    }

    if not required.issubset(columns):
        raise ValueError(
            "Relationship CSV is missing columns: "
            + repr(sorted(required - set(columns)))
        )

    relationships = {}

    for row in rows:
        rcv = row["rcv_accession"].strip().upper()

        if not rcv:
            raise ValueError("Empty RCV accession in relationship CSV.")

        if rcv in relationships:
            raise ValueError(f"Duplicate RCV relationship: {rcv}")

        if row["gene"] not in {"BRCA1", "BRCA2"}:
            raise ValueError(
                f"Unexpected gene for {rcv}: {row['gene']}"
            )

        relationships[rcv] = row

    return relationships


def load_xml_file_map():
    if not XML_DIR.exists():
        raise FileNotFoundError(XML_DIR)

    files = {}

    for path in XML_DIR.glob("*.xml"):
        rcv = path.stem.upper()

        if rcv in files:
            raise ValueError(f"Duplicate XML filename for {rcv}")

        files[rcv] = path

    return files


def parse_rcv_aggregate(root):
    reference = first_descendant(
        root,
        "ReferenceClinVarAssertion"
    )

    if reference is None:
        raise ValueError("ReferenceClinVarAssertion element missing.")

    rcv_node = None

    for element in reference.iter():
        if (
            local_name(element) == "ClinVarAccession"
            and element.get("Type") == "RCV"
        ):
            rcv_node = element
            break

    if rcv_node is None:
        raise ValueError("RCV ClinVarAccession element missing.")

    accession = rcv_node.get("Acc", "")
    version = rcv_node.get("Version", "")

    versioned_accession = (
        f"{accession}.{version}"
        if version else accession
    )

    classifications = first_descendant(
        reference,
        "Classifications"
    )

    germline = first_descendant(
        classifications,
        "GermlineClassification"
    )

    aggregate_classification = classification_value(germline)

    aggregate_review_node = first_descendant(
        germline,
        "ReviewStatus"
    )

    aggregate_review_status = (
        clean_text(" ".join(aggregate_review_node.itertext()))
        if aggregate_review_node is not None
        else ""
    )

    return (
        accession.upper(),
        versioned_accession,
        aggregate_classification,
        aggregate_review_status,
    )


def parse_scv_assertions(root, relationship, rcv_version):
    records = []
    seen_scvs = set()

    aggregate_classification = None
    aggregate_review_status = None

    reference = first_descendant(
        root,
        "ReferenceClinVarAssertion"
    )

    if reference is None:
        raise ValueError("ReferenceClinVarAssertion element missing.")

    (
        root_rcv,
        parsed_rcv_version,
        aggregate_classification,
        aggregate_review_status,
    ) = parse_rcv_aggregate(root)

    if parsed_rcv_version != rcv_version:
        raise ValueError(
            f"RCV version changed during parsing: "
            f"{parsed_rcv_version} != {rcv_version}"
        )

    for assertion in root.iter():
        if local_name(assertion) != "ClinVarAssertion":
            continue

        scv_node = None

        for element in assertion.iter():
            if (
                local_name(element) == "ClinVarAccession"
                and element.get("Type") == "SCV"
            ):
                scv_node = element
                break

        if scv_node is None:
            continue

        accession = scv_node.get("Acc", "")
        version = scv_node.get("Version", "")

        scv_accession = (
            f"{accession}.{version}"
            if version else accession
        )

        if not scv_accession:
            raise ValueError("SCV accession is empty.")

        if scv_accession in seen_scvs:
            raise ValueError(
                f"Duplicate SCV in one RCV: {scv_accession}"
            )

        seen_scvs.add(scv_accession)

        classification_node = first_descendant(
            assertion,
            "Classification"
        )

        germline_node = first_descendant(
            classification_node,
            "GermlineClassification"
        )

        oncogenicity_node = first_descendant(
            classification_node,
            "OncogenicityClassification"
        )

        somatic_node = first_descendant(
            classification_node,
            "SomaticClinicalImpact"
        )

        if germline_node is not None:
            classification_type = "germline"
            selected_node = germline_node

        elif oncogenicity_node is not None:
            classification_type = "oncogenicity"
            selected_node = oncogenicity_node

        elif somatic_node is not None:
            classification_type = "somatic_clinical_impact"
            selected_node = somatic_node

        else:
            classification_type = "none"
            selected_node = None

        germline_classification = classification_value(germline_node)

        if germline_node is None:
            classification_status = "no_germline_classification"

        elif not germline_classification:
            classification_status = "empty_germline_classification"

        else:
            classification_status = "classification_present"

        classification = classification_value(selected_node)

        review_node = first_descendant(
            classification_node,
            "ReviewStatus"
        )

        review_status = (
            clean_text(" ".join(review_node.itertext()))
            if review_node is not None
            else ""
        )

        evaluation_date = (
            classification_node.get("DateLastEvaluated", "")
            if classification_node is not None
            else ""
        )

        records.append({
            "gene": relationship["gene"],
            "vcv": relationship["vcv"],
            "variant": relationship["variant"],
            "rcv_accession": root_rcv,
            "rcv_accession_version": rcv_version,
            "scv_accession": scv_accession,
            "submitter_id": scv_node.get("OrgID", ""),
            "submitter_category": scv_node.get(
                "OrganizationCategory", ""
            ),
            "submitter_type": scv_node.get("OrgType", ""),
            "classification_type": classification_type,
            "classification": classification,
            "classification_status": classification_status,
            "review_status": review_status,
            "evaluation_date": evaluation_date,
            "aggregate_classification": aggregate_classification,
            "aggregate_review_status": aggregate_review_status,
        })

    return records


def make_key(row):
    return (
        row["rcv_accession"].split(".")[0].strip().upper(),
        row["scv_accession"].strip(),
    )


def index_rows(rows, label):
    indexed = {}
    duplicates = []

    for row in rows:
        key = make_key(row)

        if key in indexed:
            duplicates.append(key)
        else:
            indexed[key] = row

    if duplicates:
        raise ValueError(
            f"{label} contains duplicate RCV-SCV keys: "
            f"{duplicates[:5]}"
        )

    return indexed


def compare_rows(source_rows, inventory_rows):
    source_index = index_rows(source_rows, "XML source")
    inventory_index = index_rows(inventory_rows, "Assertion inventory")

    missing = sorted(set(source_index) - set(inventory_index))
    extra = sorted(set(inventory_index) - set(source_index))

    mismatches = []

    for key in sorted(set(source_index) & set(inventory_index)):
        source = source_index[key]
        inventory = inventory_index[key]

        for field in INVENTORY_FIELDS:
            source_value = source.get(field, "")
            inventory_value = inventory.get(field, "")

            if source_value != inventory_value:
                mismatches.append({
                    "key": key,
                    "field": field,
                    "xml_value": source_value,
                    "inventory_value": inventory_value,
                })

    return missing, extra, mismatches


def compare_germline_csv(inventory_rows, submission_rows):
    germline_rows = [
        row for row in inventory_rows
        if row["classification_type"] == "germline"
    ]

    inventory_index = index_rows(
        germline_rows,
        "Germline assertion inventory"
    )

    submission_index = index_rows(
        submission_rows,
        "Germline submissions CSV"
    )

    missing = sorted(set(inventory_index) - set(submission_index))
    extra = sorted(set(submission_index) - set(inventory_index))

    mismatches = []

    for key in sorted(set(inventory_index) & set(submission_index)):
        inventory = inventory_index[key]
        submission = submission_index[key]

        for field in GERMLINE_FIELDS:
            if inventory.get(field, "") != submission.get(field, ""):
                mismatches.append({
                    "key": key,
                    "field": field,
                    "inventory_value": inventory.get(field, ""),
                    "submission_value": submission.get(field, ""),
                })

    return missing, extra, mismatches


def run_validation():
    print("Loading source tables...")

    relationships = load_relationships()
    xml_files = load_xml_file_map()

    inventory_columns, inventory_rows = read_csv(INVENTORY_FILE)
    submission_columns, submission_rows = read_csv(SUBMISSION_FILE)

    missing_columns = set(INVENTORY_FIELDS) - set(inventory_columns)

    if missing_columns:
        raise ValueError(
            f"Inventory is missing columns: {sorted(missing_columns)}"
        )

    missing_submission_columns = (
        set(GERMLINE_FIELDS) - set(submission_columns)
    )

    if missing_submission_columns:
        raise ValueError(
            "Submission CSV is missing columns: "
            f"{sorted(missing_submission_columns)}"
        )

    print("Relationship rows:", len(relationships))
    print("XML files:", len(xml_files))
    print("Inventory rows:", len(inventory_rows))
    print("Germline submission rows:", len(submission_rows))

    relationship_set = set(relationships)
    xml_set = set(xml_files)

    xml_relationship_mismatch = sorted(
        relationship_set.symmetric_difference(xml_set)
    )

    source_rows = []
    xml_errors = []

    print("\nParsing all cached RCV XML files...")

    for index, rcv in enumerate(sorted(xml_files), start=1):
        path = xml_files[rcv]

        try:
            root = ET.parse(path).getroot()

            (
                parsed_rcv,
                versioned_rcv,
                _,
                _,
            ) = parse_rcv_aggregate(root)

            if parsed_rcv != rcv:
                raise ValueError(
                    f"Filename/accession mismatch: {rcv} vs {parsed_rcv}"
                )

            if rcv not in relationships:
                raise ValueError(
                    f"RCV missing from relationship table: {rcv}"
                )

            source_rows.extend(
                parse_scv_assertions(
                    root,
                    relationships[rcv],
                    versioned_rcv,
                )
            )

        except Exception as error:
            xml_errors.append(
                f"{path.name}: {type(error).__name__}: {error}"
            )

        if index % 300 == 0:
            print(f"Parsed {index}/{len(xml_files)} XML files")

    source_type_counts = Counter(
        row["classification_type"] for row in source_rows
    )

    source_status_counts = Counter(
        row["classification_status"] for row in source_rows
    )

    print("\nComparing every XML SCV with the assertion inventory...")

    source_missing, inventory_extra, inventory_mismatches = compare_rows(
        source_rows,
        inventory_rows,
    )

    print("Comparing germline inventory with analysis CSV...")

    germline_missing, germline_extra, germline_mismatches = (
        compare_germline_csv(
            inventory_rows,
            submission_rows,
        )
    )

    source_pairs = [
        (row["rcv_accession"], row["scv_accession"])
        for row in source_rows
    ]

    duplicate_source_pairs = (
        len(source_pairs) - len(set(source_pairs))
    )

    checks = {
        "xml_file_count": len(xml_files) == EXPECTED_XML_FILES,
        "relationship_count": len(relationships) == EXPECTED_XML_FILES,
        "xml_relationship_accessions": not xml_relationship_mismatch,
        "xml_parse_errors": not xml_errors,
        "source_assertion_count": len(source_rows) == EXPECTED_ASSERTIONS,
        "inventory_assertion_count": len(inventory_rows) == EXPECTED_ASSERTIONS,
        "source_duplicate_pairs": duplicate_source_pairs == 0,
        "inventory_source_missing": not source_missing,
        "inventory_source_extra": not inventory_extra,
        "inventory_field_mismatches": not inventory_mismatches,
        "source_type_counts": source_type_counts == EXPECTED_TYPE_COUNTS,
        "source_status_counts": source_status_counts == EXPECTED_STATUS_COUNTS,
        "germline_submission_count": len(submission_rows) == EXPECTED_GERMLINE,
        "germline_missing": not germline_missing,
        "germline_extra": not germline_extra,
        "germline_field_mismatches": not germline_mismatches,
    }

    lines = []

    def add(value=""):
        lines.append(str(value))

    add("BRCA CLINVAR AUDIT - INDEPENDENT ASSERTION INVENTORY VALIDATION")
    add("=" * 72)
    add()
    add("This validator independently parses the cached XML using only")
    add("Python standard-library XML and CSV tools.")
    add("It does not import the production collector or inventory builder.")
    add()
    add("SOURCE COUNTS")
    add("-" * 72)
    add(f"RCV XML files: {len(xml_files)}")
    add(f"Relationship rows: {len(relationships)}")
    add(f"SCV assertions parsed from XML: {len(source_rows)}")
    add(f"Assertion inventory rows: {len(inventory_rows)}")
    add(f"Germline submissions in analysis CSV: {len(submission_rows)}")
    add(f"Duplicate source RCV-SCV pairs: {duplicate_source_pairs}")
    add()
    add("CLASSIFICATION TYPE COUNTS FROM XML")
    add("-" * 72)

    for key, value in sorted(source_type_counts.items()):
        add(f"{key}: {value}")

    add()
    add("CLASSIFICATION STATUS COUNTS FROM XML")
    add("-" * 72)

    for key, value in sorted(source_status_counts.items()):
        add(f"{key}: {value}")

    add()
    add("INVENTORY COMPARISON")
    add("-" * 72)
    add(f"XML SCVs missing from inventory: {len(source_missing)}")
    add(f"Unexpected inventory SCVs: {len(inventory_extra)}")
    add(f"Field mismatches: {len(inventory_mismatches)}")

    for mismatch in inventory_mismatches[:10]:
        add(
            f"  {mismatch['key']} | {mismatch['field']} | "
            f"XML={mismatch['xml_value']!r} | "
            f"inventory={mismatch['inventory_value']!r}"
        )

    add()
    add("GERMLINE CSV COMPARISON")
    add("-" * 72)
    add(f"Inventory germline SCVs missing from analysis CSV: {len(germline_missing)}")
    add(f"Unexpected analysis CSV SCVs: {len(germline_extra)}")
    add(f"Germline field mismatches: {len(germline_mismatches)}")

    for mismatch in germline_mismatches[:10]:
        add(
            f"  {mismatch['key']} | {mismatch['field']} | "
            f"inventory={mismatch['inventory_value']!r} | "
            f"submission={mismatch['submission_value']!r}"
        )

    if xml_relationship_mismatch:
        add()
        add("XML/RELATIONSHIP ACCESSION DIFFERENCES")
        add("-" * 72)
        for value in xml_relationship_mismatch[:10]:
            add(f"  {value}")

    if xml_errors:
        add()
        add("XML ERRORS")
        add("-" * 72)
        for value in xml_errors[:20]:
            add(f"  {value}")

    add()
    add("VALIDATION CHECKS")
    add("-" * 72)

    for name, passed in checks.items():
        add(f"{'PASS' if passed else 'FAIL'}: {name}")

    overall = all(checks.values())

    add()
    add("=" * 72)
    add("VALIDATION STATUS: " + ("PASSED" if overall else "CHECK REQUIRED"))
    add("=" * 72)

    report = "\n".join(lines) + "\n"

    print()
    print(report)

    return report, overall


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Independently validate the complete BRCA SCV assertion "
            "inventory against all cached RCV XML records."
        )
    )

    parser.add_argument(
        "--report",
        type=Path,
        default=DEFAULT_REPORT,
        help="Validation report output path.",
    )

    parser.add_argument(
        "--overwrite-report",
        action="store_true",
        help="Allow overwriting an existing validation report.",
    )

    args = parser.parse_args()

    report, passed = run_validation()

    report_path = args.report.resolve()

    if report_path.exists() and not args.overwrite_report:
        raise FileExistsError(
            f"Report already exists: {report_path}. "
            "Choose another --report path or back it up before "
            "using --overwrite-report."
        )

    report_path.parent.mkdir(parents=True, exist_ok=True)

    temporary = report_path.with_name(report_path.name + ".tmp")

    if temporary.exists():
        raise FileExistsError(
            f"Temporary report already exists: {temporary}"
        )

    try:
        with temporary.open(
            "x",
            encoding="utf-8",
            newline="\n",
        ) as handle:
            handle.write(report)

        temporary.replace(report_path)

    except Exception:
        if temporary.exists():
            temporary.unlink()
        raise

    print("Validation report saved:", report_path)

    if not passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
