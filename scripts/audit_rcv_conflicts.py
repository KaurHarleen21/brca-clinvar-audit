import csv
import time
import requests
import xml.etree.ElementTree as ET
from pathlib import Path


INPUT_FILE = Path("data/processed/brca1_conflict_candidates_pilot.csv")
RAW_FOLDER = Path("data/raw/rcv_records")
OUTPUT_FILE = Path("data/processed/brca1_rcv_audit.csv")

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def local_tag(element):
    return element.tag.split("}")[-1]


def classification_group(classification):
    value = " ".join(classification.split()).casefold()

    if value in {"pathogenic", "likely pathogenic"}:
        return "pathogenic"

    if value == "uncertain significance":
        return "uncertain"

    if value in {"benign", "likely benign"}:
        return "benign"

    return None


def get_text(element, tag_name):
    for item in element.iter():
        if local_tag(item) == tag_name:
            return "".join(item.itertext()).strip()

    return ""


def get_scv_records(root, rcv):
    records = []

    for assertion in root.iter():
        if local_tag(assertion) != "ClinVarAssertion":
            continue

        accession = ""

        for item in assertion.iter():
            if (
                local_tag(item) == "ClinVarAccession"
                and item.get("Type") == "SCV"
            ):
                accession = item.get("Acc", "")
                version = item.get("Version", "")

                if version:
                    accession += "." + version

                break

        classification = get_text(
            assertion, "GermlineClassification"
        )

        review_status = get_text(assertion, "ReviewStatus")

        classification_date = ""

        for item in assertion.iter():
            if local_tag(item) == "Classification":
                classification_date = item.get(
                    "DateLastEvaluated", ""
                )
                break

        if accession:
            records.append({
                "rcv_accession": rcv,
                "scv_accession": accession,
                "classification": classification,
                "classification_group": classification_group(
                    classification
                ),
                "submitter_review_status": review_status,
                "date_last_evaluated": classification_date,
            })

    return records


def get_aggregate_status(root):
    for item in root.iter():
        if local_tag(item) == "ReferenceClinVarAssertion":

            for child in item.iter():
                if local_tag(child) == "GermlineClassification":
                    return get_text(child, "ReviewStatus")

    return ""


def main():

    RAW_FOLDER.mkdir(parents=True, exist_ok=True)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    all_records = []
    failed_rcvs = []

    with INPUT_FILE.open(
        "r", newline="", encoding="utf-8"
    ) as file:
        candidates = list(csv.DictReader(file))

    rcv_accessions = set()

    for candidate in candidates:

        accessions = candidate.get("rcv_accessions", "")

        for accession in accessions.split(";"):

            accession = accession.strip()

            if accession:
                rcv_accessions.add(accession)

    rcv_accessions = sorted(rcv_accessions)

    print("Unique RCV records to inspect:", len(rcv_accessions))

    for index, rcv in enumerate(rcv_accessions, start=1):

        print(
            f"Processing {index}/{len(rcv_accessions)}: {rcv}"
        )

        xml_file = RAW_FOLDER / f"{rcv.lower()}.xml"

        try:

            if xml_file.exists():

                root = ET.parse(xml_file).getroot()

            else:

                response = requests.get(
                    BASE_URL,
                    params={
                        "db": "clinvar",
                        "rettype": "clinvarset",
                        "id": rcv,
                    },
                    timeout=30,
                )

                response.raise_for_status()

                xml_file.write_bytes(response.content)

                root = ET.fromstring(response.content)

            records = get_scv_records(root, rcv)

            aggregate_status = get_aggregate_status(root)

            classified_submissions = [
                record for record in records
                if record["classification"].strip()
            ]

            recognized_submissions = [
                record for record in classified_submissions
                if record["classification_group"] is not None
            ]

            unknown_classifications = (
                len(classified_submissions)
                - len(recognized_submissions)
            )

            groups = [
                record["classification_group"]
                for record in recognized_submissions
            ]

            if len(groups) < 2:

                agreement_status = "not_assessable"

            elif len(set(groups)) == 1:

                agreement_status = "concordant"

            else:

                agreement_status = "discordant"

            for record in records:

                record["aggregate_review_status"] = aggregate_status

                record["rcv_agreement_status"] = agreement_status

                record["same_rcv_disagreement"] = (
                    agreement_status == "discordant"
                )

                record["classified_submission_count"] = (
                    len(classified_submissions)
                )

                record["recognized_submission_count"] = (
                    len(recognized_submissions)
                )

                record["unknown_classification_count"] = (
                    unknown_classifications
                )

                record["distinct_classification_count"] = (
                    len(set(groups))
                )

                all_records.append(record)

            print(
                "  SCVs:", len(records),
                "| Classified:", len(classified_submissions),
                "| Recognized:", len(recognized_submissions),
                "| Unknown:", unknown_classifications,
                "| RCV status:", agreement_status
            )

        except (
            requests.RequestException,
            ET.ParseError,
            OSError
        ) as error:

            failed_rcvs.append(rcv)

            print("  ERROR:", error)

        time.sleep(0.4)

    if all_records:

        fieldnames = list(all_records[0].keys())

        with OUTPUT_FILE.open(
            "w", newline="", encoding="utf-8"
        ) as file:

            writer = csv.DictWriter(
                file, fieldnames=fieldnames
            )

            writer.writeheader()
            writer.writerows(all_records)

    print("\nAUDIT FINISHED")

    print("SCV submissions extracted:", len(all_records))

    print("RCV records that failed:", len(failed_rcvs))

    if failed_rcvs:
        print("Failed RCVs:", ", ".join(failed_rcvs))

    print("Output saved to:", OUTPUT_FILE)


if __name__ == "__main__":
    main()