import csv
import xml.etree.ElementTree as ET
from pathlib import Path


XML_FILE = Path("data/raw/rcv007129654.xml")
OUTPUT_FILE = Path("data/processed/rcv_submissions.csv")


def get_tag(element):
    return element.tag.split("}")[-1]


def get_text(element, tag_names):
    for item in element.iter():
        if get_tag(item) in tag_names and item.text:
            return item.text.strip()

    return ""


def extract_scv(assertion):

    for item in assertion.iter():
        if get_tag(item) == "ClinVarAccession":

            accession = (
                item.get("Acc")
                or item.get("Accession")
                or ""
            )

            if accession.startswith("SCV"):
                version = item.get("Version", "")
                return f"{accession}.{version}" if version else accession

    return ""


def extract_classification(assertion):

    for item in assertion.iter():

        if get_tag(item) == "Classification":

            date = item.get("DateLastEvaluated", "")
            classification = ""
            review_status = ""

            for child in item.iter():

                tag = get_tag(child)
                value = (child.text or "").strip()

                if tag == "GermlineClassification":
                    classification = value

                elif tag == "ReviewStatus":
                    review_status = value

            return classification, review_status, date

    return "", "", ""

def main():

    if not XML_FILE.exists():
        raise FileNotFoundError(
            f"XML file not found: {XML_FILE}"
        )

    root = ET.parse(XML_FILE).getroot()

    records = []

    for element in root.iter():

        if get_tag(element) != "ClinVarAssertion":
            continue

        scv = extract_scv(element)

        if not scv:
            continue

        classification, review_status, date = (
            extract_classification(element)
        )

        records.append({
            "scv_accession": scv,
            "classification": classification,
            "review_status": review_status,
            "evaluation_date": date
        })

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with OUTPUT_FILE.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=[
                "scv_accession",
                "classification",
                "review_status",
                "evaluation_date"
            ]
        )

        writer.writeheader()
        writer.writerows(records)

    print("RCV:", "RCV007129654")
    print("SCV submissions extracted:", len(records))
    print("Saved to:", OUTPUT_FILE)


if __name__ == "__main__":
    main()