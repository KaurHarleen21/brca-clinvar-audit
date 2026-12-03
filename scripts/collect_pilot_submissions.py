import csv
import json
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests


PROJECT_DIR = Path(__file__).resolve().parents[1]

RAW_DIR = PROJECT_DIR / "data" / "raw"
RCV_DIR = RAW_DIR / "rcv_records"
OUTPUT_FILE = PROJECT_DIR / "data" / "processed" / "pilot_submissions.csv"

GENE_FILES = {
    "BRCA1": RAW_DIR / "brca1_pilot.json",
    "BRCA2": RAW_DIR / "brca2_pilot.json",
}

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

session = requests.Session()
session.headers.update({
    "User-Agent": "brca-clinvar-audit/0.1"
})


def local_name(element):
    return element.tag.split("}")[-1]


def load_pilot_records(gene, file_path):

    with file_path.open(encoding="utf-8") as file:
        data = json.load(file)

    records = data["variant_summaries"]
    record_ids = data["search_results"]["idlist"]

    variants = []

    for record_id in record_ids:
        variant = records.get(record_id)

        if not variant:
            continue

        for rcv in variant.get(
            "supporting_submissions", {}
        ).get("rcv", []):

            variants.append({
                "gene": gene,
                "vcv": variant.get("accession_version", ""),
                "variant": variant.get("title", ""),
                "rcv": rcv
            })

    return variants


def fetch_rcv(rcv):

    time.sleep(0.4)

    response = session.get(
        f"{BASE_URL}/efetch.fcgi",
        params={
            "db": "clinvar",
            "rettype": "clinvarset",
            "id": rcv,
            "tool": "brca_clinvar_audit"
        },
        timeout=30
    )

    response.raise_for_status()

    return response.content


def extract_submissions(xml_data):

    root = ET.fromstring(xml_data)
    submissions = []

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

        scv = f"{accession}.{version}" if version else accession

        classification = ""
        review_status = ""
        evaluation_date = ""

        for element in assertion.iter():

            if local_name(element) == "Classification":

                evaluation_date = element.get(
                    "DateLastEvaluated", ""
                )

                for child in element.iter():

                    tag = local_name(child)
                    value = (child.text or "").strip()

                    if tag == "GermlineClassification":
                        classification = value

                    elif tag == "ReviewStatus":
                        review_status = value

                break

        submissions.append({
            "scv": scv,
            "submitter_id": scv_node.get("OrgID", ""),
            "submitter_category": scv_node.get(
                "OrganizationCategory", ""
            ),
            "classification": classification,
            "review_status": review_status,
            "evaluation_date": evaluation_date
        })

    return submissions


def main():

    RCV_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    all_variants = []

    for gene, file_path in GENE_FILES.items():

        variants = load_pilot_records(gene, file_path)
        all_variants.extend(variants)

        print(f"{gene}: {len(variants)} RCV links found")

    rows = []
    xml_cache = {}
    empty_rcvs = []

    for index, variant in enumerate(all_variants, start=1):

        rcv = variant["rcv"]

        print(f"Processing {index}/{len(all_variants)}: {rcv}")

        try:

            if rcv not in xml_cache:

                xml_data = fetch_rcv(rcv)
                xml_cache[rcv] = xml_data

                xml_file = RCV_DIR / f"{rcv.lower()}.xml"
                xml_file.write_bytes(xml_data)

            else:
                xml_data = xml_cache[rcv]

            submissions = extract_submissions(xml_data)

            if not submissions:
                empty_rcvs.append(rcv)

            for submission in submissions:

                rows.append({
                    "gene": variant["gene"],
                    "vcv": variant["vcv"],
                    "variant": variant["variant"],
                    "rcv": rcv,
                    **submission
                })

        except requests.RequestException as error:

            print(f"Request failed for {rcv}: {error}")

        except ET.ParseError as error:

            print(f"XML parsing failed for {rcv}: {error}")

    columns = [
        "gene",
        "vcv",
        "variant",
        "rcv",
        "scv",
        "submitter_id",
        "submitter_category",
        "classification",
        "review_status",
        "evaluation_date"
    ]

    with OUTPUT_FILE.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    print("\nDATA COLLECTION COMPLETE")
    print("RCV records requested:", len(all_variants))
    print("Unique RCV records retrieved:", len(xml_cache))
    print("SCV submissions extracted:", len(rows))
    print("RCVs without extracted submissions:", len(empty_rcvs))
    print("CSV saved to:", OUTPUT_FILE)


if __name__ == "__main__":
    main()