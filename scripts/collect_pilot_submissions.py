"""Failure-safe ClinVar RCV collector for the BRCA ClinVar Audit.

The collector never writes to final research outputs until every requested RCV
has been retrieved, parsed, extracted, and validated in a temporary workspace.
Existing outputs are refused by default. Replacing them requires the explicit
--replace-existing flag and creates a SHA-256-verified backup first.
"""

import argparse
import csv
import json
import os
import shutil
import tempfile
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import requests


PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw"
RCV_DIR = RAW_DIR / "rcv_records_sample"
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"

RELATIONSHIP_FILE = PROCESSED_DIR / "brca_vcv_rcv_links.csv"
SUBMISSION_FILE = PROCESSED_DIR / "brca_scv_submissions.csv"
ASSERTION_INVENTORY_FILE = PROCESSED_DIR / "brca_scv_assertion_inventory.csv"
SUMMARY_FILE = PROCESSED_DIR / "brca_rcv_collection_log.csv"

GENE_FILES = {
    "BRCA1": RAW_DIR / "brca1_pilot.json",
    "BRCA2": RAW_DIR / "brca2_pilot.json",
}

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BATCH_SIZE = 25
MAX_RETRIES = 3

RELATIONSHIP_COLUMNS = ["gene", "vcv", "variant", "rcv_accession"]
SUBMISSION_COLUMNS = [
    "gene", "vcv", "variant", "rcv_accession",
    "rcv_accession_version", "scv_accession", "submitter_id",
    "submitter_category", "submitter_type", "classification",
    "review_status", "evaluation_date", "aggregate_classification",
    "aggregate_review_status",
]
INVENTORY_COLUMNS = [
    "gene", "vcv", "variant", "rcv_accession",
    "rcv_accession_version", "scv_accession", "submitter_id",
    "submitter_category", "submitter_type", "classification_type",
    "classification", "classification_status", "review_status",
    "evaluation_date", "aggregate_classification", "aggregate_review_status",
]
SUMMARY_COLUMNS = [
    "gene", "vcv", "variant", "rcv_accession",
    "rcv_accession_version", "aggregate_classification",
    "aggregate_review_status", "scv_assertions_total",
    "germline_scv_count", "scv_without_germline_classification_count",
    "retrieval_status", "retrieved_at_utc", "error",
]

session = requests.Session()
session.headers.update({"User-Agent": "brca-clinvar-audit/0.1"})


class CollectionError(RuntimeError):
    """Raised when a complete, internally consistent collection is not available."""


def local_name(element):
    return element.tag.split("}")[-1]


def clean_text(element):
    if element is None:
        return ""
    return " ".join("".join(element.itertext()).split())


def find_first(parent, tag_name):
    if parent is None:
        return None
    for element in parent.iter():
        if local_name(element) == tag_name:
            return element
    return None


def accession_base(accession):
    return str(accession or "").split(".")[0].strip()


def classification_value(element):
    if element is None:
        return ""
    description = find_first(element, "Description")
    if description is not None:
        return clean_text(description)
    parts = []
    for item in element.iter():
        if local_name(item) == "ReviewStatus":
            continue
        if item.text and item.text.strip():
            parts.append(item.text.strip())
    return " ".join(parts)


def write_csv(path, columns, rows):
    """Write a CSV via a sibling temporary file, then atomically replace path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            newline="",
            encoding="utf-8",
            prefix=f".{path.name}.",
            suffix=".tmp",
            dir=path.parent,
            delete=False,
        ) as file:
            temporary_path = Path(file.name)
            writer = csv.DictWriter(file, fieldnames=columns, extrasaction="raise")
            writer.writeheader()
            writer.writerows(rows)
            file.flush()
            os.fsync(file.fileno())
        os.replace(temporary_path, path)
    except Exception:
        if temporary_path is not None:
            try:
                temporary_path.unlink(missing_ok=True)
            except OSError:
                pass
        raise


def load_relationships():
    relationships = {}
    for gene, file_path in GENE_FILES.items():
        if not file_path.is_file():
            raise FileNotFoundError(file_path)
        with file_path.open(encoding="utf-8", newline="") as file:
            data = json.load(file)
        try:
            summaries = data["variant_summaries"]
            record_ids = data["search_results"]["idlist"]
        except (KeyError, TypeError) as error:
            raise ValueError(f"Unexpected ClinVar JSON structure in {file_path}") from error
        if not isinstance(summaries, dict) or not isinstance(record_ids, list):
            raise ValueError(f"Invalid variant summaries or idlist in {file_path}")
        gene_count = 0
        for record_id in record_ids:
            variant = summaries.get(record_id)
            if not variant:
                raise ValueError(f"Missing variant summary: {record_id}")
            vcv = str(variant.get("accession_version", "")).strip()
            title = str(variant.get("title", "")).strip()
            if not vcv:
                raise ValueError(f"Missing VCV accession for record {record_id}")
            rcv_list = (
                variant.get("supporting_submissions", {}).get("rcv", [])
                if isinstance(variant.get("supporting_submissions", {}), dict)
                else []
            )
            if not isinstance(rcv_list, list):
                raise ValueError(f"Invalid RCV list for variant {vcv}")
            for raw_rcv in rcv_list:
                rcv = accession_base(raw_rcv)
                if not rcv.startswith("RCV"):
                    raise ValueError(f"Unexpected RCV accession: {raw_rcv}")
                relationships.setdefault(rcv, set()).add((gene, vcv, title))
                gene_count += 1
        print(f"{gene}: {gene_count} VCV-RCV links")
    if not relationships:
        raise CollectionError("No RCV relationships were found in the source JSON files.")
    return relationships


def save_relationships(relationships, path):
    rows = []
    for rcv, links in sorted(relationships.items()):
        for gene, vcv, variant in sorted(links):
            rows.append({
                "gene": gene,
                "vcv": vcv,
                "variant": variant,
                "rcv_accession": rcv,
            })
    write_csv(path, RELATIONSHIP_COLUMNS, rows)
    return rows


def fetch_batch(rcvs):
    last_error = None
    for attempt in range(MAX_RETRIES):
        try:
            time.sleep(0.4)
            response = session.post(
                f"{BASE_URL}/efetch.fcgi",
                data={
                    "db": "clinvar",
                    "rettype": "clinvarset",
                    "id": ",".join(rcvs),
                    "tool": "brca_clinvar_audit",
                },
                timeout=120,
            )
            response.raise_for_status()
            return ET.fromstring(response.content)
        except (requests.RequestException, ET.ParseError) as error:
            last_error = error
            print(f"Retry {attempt + 1}/{MAX_RETRIES}: {error}")
            time.sleep(2 ** attempt)
    if last_error is None:
        raise CollectionError("Fetch failed without a recorded exception.")
    raise last_error


def get_rcv_accession(clinvar_set):
    reference = find_first(clinvar_set, "ReferenceClinVarAssertion")
    if reference is None:
        return "", ""
    for item in reference.iter():
        if local_name(item) == "ClinVarAccession" and item.get("Type") == "RCV":
            return item.get("Acc", ""), item.get("Version", "")
    return "", ""


def parse_batch(root, requested):
    records = {}
    requested = {accession_base(item) for item in requested}
    for item in root.iter():
        if local_name(item) != "ClinVarSet":
            continue
        accession, version = get_rcv_accession(item)
        if not accession:
            continue
        base = accession_base(accession)
        if base not in requested:
            continue
        if base in records:
            raise ValueError(f"Duplicate RCV returned: {base}")
        records[base] = (item, accession, version)
    return records


def retrieve_records(rcvs):
    """Fetch a batch, splitting failed batches and retrying missing RCVs individually."""
    rcvs = list(dict.fromkeys(accession_base(item) for item in rcvs))
    if not rcvs:
        return {}, {}
    try:
        root = fetch_batch(rcvs)
        records = parse_batch(root, rcvs)
    except (requests.RequestException, ET.ParseError, ValueError) as error:
        if len(rcvs) == 1:
            return {}, {rcvs[0]: str(error)}
        midpoint = len(rcvs) // 2
        left, left_errors = retrieve_records(rcvs[:midpoint])
        right, right_errors = retrieve_records(rcvs[midpoint:])
        left.update(right)
        left_errors.update(right_errors)
        return left, left_errors
    errors = {}
    missing = [rcv for rcv in rcvs if rcv not in records]
    for rcv in missing:
        try:
            single_root = fetch_batch([rcv])
            single_record = parse_batch(single_root, [rcv])
            if rcv in single_record:
                records.update(single_record)
            else:
                errors[rcv] = "RCV not returned after individual retry"
        except (requests.RequestException, ET.ParseError, ValueError) as error:
            errors[rcv] = str(error)
    return records, errors


def extract_rcv_information(clinvar_set):
    reference = find_first(clinvar_set, "ReferenceClinVarAssertion")
    germline = find_first(reference, "GermlineClassification")
    aggregate_classification = classification_value(germline)
    review_node = find_first(germline, "ReviewStatus")
    aggregate_review_status = clean_text(review_node)
    return aggregate_classification, aggregate_review_status


def extract_scv_submissions(clinvar_set):
    submissions = []
    total_assertions = 0
    without_germline_classification = 0
    for assertion in clinvar_set.iter():
        if local_name(assertion) != "ClinVarAssertion":
            continue
        scv_node = None
        for item in assertion.iter():
            if local_name(item) == "ClinVarAccession" and item.get("Type") == "SCV":
                scv_node = item
                break
        if scv_node is None:
            continue
        total_assertions += 1
        accession = scv_node.get("Acc", "")
        version = scv_node.get("Version", "")
        scv = f"{accession}.{version}" if version else accession
        if not accession:
            raise ValueError("SCV assertion has an empty accession.")
        classification_node = find_first(assertion, "Classification")
        germline_node = find_first(classification_node, "GermlineClassification")
        oncogenicity_node = find_first(classification_node, "OncogenicityClassification")
        somatic_node = find_first(classification_node, "SomaticClinicalImpact")
        if germline_node is not None:
            classification_type = "germline"
            selected_classification_node = germline_node
        elif oncogenicity_node is not None:
            classification_type = "oncogenicity"
            selected_classification_node = oncogenicity_node
        elif somatic_node is not None:
            classification_type = "somatic_clinical_impact"
            selected_classification_node = somatic_node
        else:
            classification_type = "none"
            selected_classification_node = None
        if germline_node is None:
            without_germline_classification += 1
            classification_status = "no_germline_classification"
        else:
            classification_status = "classification_present"
            if not classification_value(germline_node):
                classification_status = "empty_germline_classification"
        classification = classification_value(selected_classification_node)
        review_node = find_first(classification_node, "ReviewStatus")
        review_status = clean_text(review_node)
        evaluation_date = (
            classification_node.get("DateLastEvaluated", "")
            if classification_node is not None else ""
        )
        submissions.append({
            "scv_accession": scv,
            "submitter_id": scv_node.get("OrgID", ""),
            "submitter_category": scv_node.get("OrganizationCategory", ""),
            "submitter_type": scv_node.get("OrgType", ""),
            "classification_type": classification_type,
            "classification": classification,
            "classification_status": classification_status,
            "review_status": review_status,
            "evaluation_date": evaluation_date,
        })
    return submissions, total_assertions, without_germline_classification


def existing_output_paths():
    candidates = [
        RELATIONSHIP_FILE,
        SUBMISSION_FILE,
        ASSERTION_INVENTORY_FILE,
        SUMMARY_FILE,
        RCV_DIR,
    ]
    return [Path(path) for path in candidates if Path(path).exists()]


def require_safe_output_policy(replace_existing):
    existing = existing_output_paths()
    if existing and not replace_existing:
        names = "\n".join(f"  - {path}" for path in existing)
        raise CollectionError(
            "Existing collection outputs were found. No network requests were made "
            "and no files were changed. To deliberately replace them, rerun with "
            "--replace-existing. Existing outputs will first be backed up and "
            "SHA-256 verified.\n" + names
        )


def _sha256(path):
    import hashlib
    digest = hashlib.sha256()
    with Path(path).open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _iter_files(path):
    path = Path(path)
    if path.is_file():
        yield path
    elif path.is_dir():
        for item in sorted(path.rglob("*")):
            if item.is_file():
                yield item


def create_verified_backup():
    """Copy current outputs outside the repository and verify every copied file."""
    sources = existing_output_paths()
    if not sources:
        return None
    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    backup_root = PROJECT_DIR.parent / f"{PROJECT_DIR.name}-collector-backup-{timestamp}"
    backup_root.mkdir(parents=False, exist_ok=False)
    original_root = backup_root / "original"
    manifest_rows = []
    try:
        for source in sources:
            relative = source.relative_to(PROJECT_DIR)
            destination = original_root / relative
            if source.is_dir():
                shutil.copytree(source, destination)
            else:
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, destination)
        for source in sources:
            relative = source.relative_to(PROJECT_DIR)
            copied = original_root / relative
            source_files = list(_iter_files(source))
            copied_files = list(_iter_files(copied))
            if len(source_files) != len(copied_files):
                raise CollectionError(f"Backup file-count mismatch for {source}")
            for source_file in source_files:
                rel_file = source_file.relative_to(PROJECT_DIR)
                copied_file = original_root / rel_file
                source_hash = _sha256(source_file)
                copied_hash = _sha256(copied_file)
                if source_hash != copied_hash:
                    raise CollectionError(f"Backup checksum mismatch: {source_file}")
                manifest_rows.append({
                    "project_relative_path": str(rel_file).replace("\\", "/"),
                    "size_bytes": source_file.stat().st_size,
                    "sha256": source_hash,
                })
        write_csv(
            backup_root / "backup_manifest.csv",
            ["project_relative_path", "size_bytes", "sha256"],
            manifest_rows,
        )
        print(f"Verified backup created: {backup_root}")
        print(f"Files backed up and verified: {len(manifest_rows)}")
        return backup_root
    except Exception:
        # Preserve an incomplete backup for diagnosis; final outputs remain untouched.
        print(f"WARNING: Backup creation failed. Partial backup retained at {backup_root}")
        raise


def _validate_xml_cache(xml_dir, expected_rcvs):
    xml_files = sorted(Path(xml_dir).glob("*.xml"))
    names = {path.stem.upper() for path in xml_files}
    expected = {item.upper() for item in expected_rcvs}
    if len(xml_files) != len(expected) or names != expected:
        raise CollectionError(
            f"Staged XML cache mismatch: expected {len(expected)}, found {len(xml_files)}"
        )
    for path in xml_files:
        try:
            root = ET.parse(path).getroot()
        except ET.ParseError as error:
            raise CollectionError(f"Invalid staged XML file: {path.name}") from error
        accession, _ = get_rcv_accession(root)
        if accession_base(accession).upper() != path.stem.upper():
            raise CollectionError(f"RCV accession does not match XML filename: {path.name}")


def validate_collection(expected_rcvs, all_records, summary_rows,
                        inventory_rows, submission_rows):
    expected = set(expected_rcvs)
    retrieved = set(all_records)
    if retrieved != expected:
        missing = sorted(expected - retrieved)
        extra = sorted(retrieved - expected)
        raise CollectionError(
            f"RCV retrieval set mismatch; missing={missing[:10]}, extra={extra[:10]}"
        )
    summary_by_rcv = {row["rcv_accession"]: row for row in summary_rows}
    if len(summary_rows) != len(expected) or set(summary_by_rcv) != expected:
        raise CollectionError("Collection log does not contain exactly one row per requested RCV.")
    inventory_by_rcv = {}
    for row in inventory_rows:
        inventory_by_rcv.setdefault(row["rcv_accession"], []).append(row)
    for rcv in expected:
        summary = summary_by_rcv[rcv]
        assertions = inventory_by_rcv.get(rcv, [])
        germline_count = sum(row["classification_type"] == "germline" for row in assertions)
        without_germline = sum(
            row["classification_status"] == "no_germline_classification"
            for row in assertions
        )
        if int(summary["scv_assertions_total"]) != len(assertions):
            raise CollectionError(f"SCV assertion count mismatch for {rcv}")
        if int(summary["germline_scv_count"]) != germline_count:
            raise CollectionError(f"Germline SCV count mismatch for {rcv}")
        if int(summary["scv_without_germline_classification_count"]) != without_germline:
            raise CollectionError(f"Non-germline assertion count mismatch for {rcv}")
        if summary["retrieval_status"] not in {
            "retrieved", "retrieved_no_germline_scv"
        }:
            raise CollectionError(f"Unexpected retrieval status for {rcv}")
        expected_status = "retrieved" if germline_count > 0 else "retrieved_no_germline_scv"
        if summary["retrieval_status"] != expected_status:
            raise CollectionError(f"Retrieval status/count contradiction for {rcv}")
    inventory_germline_pairs = [
        (row["rcv_accession"], row["scv_accession"])
        for row in inventory_rows if row["classification_type"] == "germline"
    ]
    submission_pairs = [
        (row["rcv_accession"], row["scv_accession"])
        for row in submission_rows
    ]
    if len(inventory_germline_pairs) != len(set(inventory_germline_pairs)):
        raise CollectionError("Duplicate germline RCV-SCV pair in assertion inventory.")
    if len(submission_pairs) != len(set(submission_pairs)):
        raise CollectionError("Duplicate RCV-SCV pair in germline submission table.")
    if set(inventory_germline_pairs) != set(submission_pairs):
        raise CollectionError("Germline submission table does not match assertion inventory.")


def _rollback_outputs(backup_root, previous_xml_dir, had_xml, csv_destinations,
                      originally_existing):
    for destination in csv_destinations:
        relative = destination.relative_to(PROJECT_DIR)
        backup_file = (
            backup_root / "original" / relative
            if backup_root is not None else None
        )
        if destination in originally_existing:
            if backup_file is None or not backup_file.is_file():
                raise CollectionError(f"Cannot restore original file: {destination}")
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(backup_file, destination)
        else:
            destination.unlink(missing_ok=True)
    if RCV_DIR.exists():
        shutil.rmtree(RCV_DIR)
    if had_xml:
        if previous_xml_dir.exists():
            previous_xml_dir.rename(RCV_DIR)
        else:
            backup_dir = backup_root / "original" / RCV_DIR.relative_to(PROJECT_DIR)
            if not backup_dir.is_dir():
                raise CollectionError("Cannot restore original XML cache.")
            shutil.copytree(backup_dir, RCV_DIR)


def install_staged_outputs(stage_root, backup_root):
    """Install validated staged outputs, rolling back on an ordinary exception.

    Files are individually replaced atomically on the same volume. Windows and
    ordinary filesystems do not provide a single atomic transaction spanning
    several CSVs and a directory; a verified backup plus rollback protects
    against an exception during installation, but not abrupt power loss.
    """
    stage_root = Path(stage_root)
    staged_processed = stage_root / "processed"
    staged_xml = stage_root / "rcv_records_sample"
    csv_destinations = [
        RELATIONSHIP_FILE, SUBMISSION_FILE,
        ASSERTION_INVENTORY_FILE, SUMMARY_FILE,
    ]
    staged_csvs = [
        staged_processed / RELATIONSHIP_FILE.name,
        staged_processed / SUBMISSION_FILE.name,
        staged_processed / ASSERTION_INVENTORY_FILE.name,
        staged_processed / SUMMARY_FILE.name,
    ]
    for staged in staged_csvs:
        if not staged.is_file():
            raise CollectionError(f"Staged CSV is missing: {staged}")
    if not staged_xml.is_dir():
        raise CollectionError("Staged XML cache directory is missing.")
    originally_existing = set(existing_output_paths())
    had_xml = RCV_DIR in originally_existing
    previous_xml_dir = stage_root / "previous_rcv_records_sample"
    xml_moved = False
    try:
        RCV_DIR.parent.mkdir(parents=True, exist_ok=True)
        if had_xml:
            RCV_DIR.rename(previous_xml_dir)
            xml_moved = True
        staged_xml.rename(RCV_DIR)
        for staged, destination in zip(staged_csvs, csv_destinations):
            destination.parent.mkdir(parents=True, exist_ok=True)
            os.replace(staged, destination)
    except Exception as install_error:
        try:
            _rollback_outputs(
                backup_root, previous_xml_dir, had_xml,
                csv_destinations, originally_existing
            )
        except Exception as rollback_error:
            raise CollectionError(
                "Installation failed and automatic rollback also failed. "
                f"Verified backup: {backup_root}. Install error: {install_error}. "
                f"Rollback error: {rollback_error}"
            ) from install_error
        raise CollectionError(
            f"Installation failed; previous outputs were restored. Error: {install_error}"
        ) from install_error
    if xml_moved and previous_xml_dir.exists():
        try:
            shutil.rmtree(previous_xml_dir)
        except OSError as error:
            print(f"WARNING: Old XML cache retained in staging area: {error}")


def build_rows(rcv_accessions, relationships, all_records, timestamp, xml_stage_dir):
    submission_rows = []
    inventory_rows = []
    summary_rows = []
    xml_stage_dir.mkdir(parents=True, exist_ok=True)
    for index, rcv in enumerate(rcv_accessions, start=1):
        print(f"Processing record {index}/{len(rcv_accessions)}")
        links = sorted(relationships[rcv])
        gene_names = ";".join(sorted({link[0] for link in links}))
        vcv_names = ";".join(sorted({link[1] for link in links}))
        variant_names = ";".join(sorted({link[2] for link in links}))
        clinvar_set, accession, version = all_records[rcv]
        if accession_base(accession) != rcv:
            raise CollectionError(f"Retrieved accession mismatch for {rcv}: {accession}")
        versioned_accession = f"{accession}.{version}" if version else accession
        xml_file = xml_stage_dir / f"{rcv.lower()}.xml"
        xml_file.write_bytes(ET.tostring(
            clinvar_set, encoding="utf-8", xml_declaration=True
        ))
        aggregate_classification, aggregate_status = extract_rcv_information(clinvar_set)
        submissions, total_assertions, without_germline = extract_scv_submissions(clinvar_set)
        metadata = {
            "gene": gene_names,
            "vcv": vcv_names,
            "variant": variant_names,
            "rcv_accession": rcv,
            "rcv_accession_version": versioned_accession,
        }
        for submission in submissions:
            inventory_rows.append({
                **metadata,
                **submission,
                "aggregate_classification": aggregate_classification,
                "aggregate_review_status": aggregate_status,
            })
            if submission["classification_type"] == "germline":
                submission_rows.append({
                    **metadata,
                    "scv_accession": submission["scv_accession"],
                    "submitter_id": submission["submitter_id"],
                    "submitter_category": submission["submitter_category"],
                    "submitter_type": submission["submitter_type"],
                    "classification": submission["classification"],
                    "review_status": submission["review_status"],
                    "evaluation_date": submission["evaluation_date"],
                    "aggregate_classification": aggregate_classification,
                    "aggregate_review_status": aggregate_status,
                })
        germline_count = total_assertions - without_germline
        summary_rows.append({
            "gene": gene_names,
            "vcv": vcv_names,
            "variant": variant_names,
            "rcv_accession": rcv,
            "rcv_accession_version": versioned_accession,
            "aggregate_classification": aggregate_classification,
            "aggregate_review_status": aggregate_status,
            "scv_assertions_total": total_assertions,
            "germline_scv_count": germline_count,
            "scv_without_germline_classification_count": without_germline,
            "retrieval_status": (
                "retrieved" if germline_count > 0 else "retrieved_no_germline_scv"
            ),
            "retrieved_at_utc": timestamp,
            "error": "",
        })
    return submission_rows, inventory_rows, summary_rows


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Collect and validate BRCA1/BRCA2 ClinVar RCV records safely."
    )
    parser.add_argument(
        "--replace-existing",
        action="store_true",
        help="Replace existing collection outputs only after a verified backup is created.",
    )
    args = parser.parse_args(argv)

    # This check occurs before any network request or write to the project data.
    require_safe_output_policy(args.replace_existing)
    relationships = load_relationships()
    rcv_accessions = sorted(relationships)
    print("\nTOTAL UNIQUE RCVs:", len(rcv_accessions))

    with tempfile.TemporaryDirectory(
        prefix=".brca_collection_stage_", dir=PROJECT_DIR
    ) as temporary_directory:
        stage_root = Path(temporary_directory)
        staged_processed = stage_root / "processed"
        staged_xml = stage_root / "rcv_records_sample"
        staged_processed.mkdir(parents=True, exist_ok=True)

        all_records = {}
        all_errors = {}
        total_batches = (len(rcv_accessions) + BATCH_SIZE - 1) // BATCH_SIZE
        for index, start in enumerate(range(0, len(rcv_accessions), BATCH_SIZE), start=1):
            batch = rcv_accessions[start:start + BATCH_SIZE]
            print(f"\nBatch {index}/{total_batches}: {len(batch)} RCVs")
            records, errors = retrieve_records(batch)
            all_records.update(records)
            all_errors.update(errors)
            print("Retrieved in this batch:", len(records))

        missing = sorted(set(rcv_accessions) - set(all_records))
        if all_errors or missing or set(all_records) != set(rcv_accessions):
            details = [f"{rcv}: {all_errors.get(rcv, 'not returned')}" for rcv in missing[:15]]
            raise CollectionError(
                "Collection incomplete. Existing outputs were not changed. "
                f"Requested={len(rcv_accessions)}, retrieved={len(all_records)}, "
                f"errors={len(all_errors)}, missing={len(missing)}. "
                + " | ".join(details)
            )

        timestamp = datetime.now(timezone.utc).isoformat()
        submission_rows, inventory_rows, summary_rows = build_rows(
            rcv_accessions, relationships, all_records, timestamp, staged_xml
        )
        validate_collection(
            rcv_accessions, all_records, summary_rows,
            inventory_rows, submission_rows
        )
        _validate_xml_cache(staged_xml, rcv_accessions)
        relationship_rows = save_relationships(
            relationships, staged_processed / RELATIONSHIP_FILE.name
        )
        write_csv(staged_processed / SUBMISSION_FILE.name, SUBMISSION_COLUMNS, submission_rows)
        write_csv(staged_processed / ASSERTION_INVENTORY_FILE.name, INVENTORY_COLUMNS, inventory_rows)
        write_csv(staged_processed / SUMMARY_FILE.name, SUMMARY_COLUMNS, summary_rows)

        # Check CSV row counts by reading the staged files back before installation.
        with (staged_processed / RELATIONSHIP_FILE.name).open(encoding="utf-8", newline="") as file:
            if sum(1 for _ in csv.DictReader(file)) != len(relationship_rows):
                raise CollectionError("Staged relationship CSV failed read-back validation.")
        with (staged_processed / SUBMISSION_FILE.name).open(encoding="utf-8", newline="") as file:
            if sum(1 for _ in csv.DictReader(file)) != len(submission_rows):
                raise CollectionError("Staged germline submission CSV failed read-back validation.")
        with (staged_processed / ASSERTION_INVENTORY_FILE.name).open(encoding="utf-8", newline="") as file:
            if sum(1 for _ in csv.DictReader(file)) != len(inventory_rows):
                raise CollectionError("Staged assertion inventory CSV failed read-back validation.")
        with (staged_processed / SUMMARY_FILE.name).open(encoding="utf-8", newline="") as file:
            if sum(1 for _ in csv.DictReader(file)) != len(summary_rows):
                raise CollectionError("Staged collection log failed read-back validation.")

        backup_root = create_verified_backup()
        install_staged_outputs(stage_root, backup_root)

    print("\nCOLLECTION COMPLETE")
    print("Unique RCVs requested:", len(rcv_accessions))
    print("RCV records retrieved:", len(all_records))
    print("RCV records failed:", len(all_errors))
    print("VCV-RCV relationship rows:", len(relationship_rows))
    print("SCV germline submissions:", len(submission_rows))
    print("SCV assertion inventory:", len(inventory_rows))
    print("Relationship CSV:", RELATIONSHIP_FILE)
    print("Submission CSV:", SUBMISSION_FILE)
    print("Assertion inventory CSV:", ASSERTION_INVENTORY_FILE)
    print("RCV log:", SUMMARY_FILE)
    print("XML cache:", RCV_DIR)
    if backup_root is not None:
        print("Verified previous-output backup:", backup_root)


if __name__ == "__main__":
    main()
