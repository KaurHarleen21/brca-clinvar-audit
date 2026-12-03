import csv
import time
from pathlib import Path

import requests


BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

QUERY = (
    'BRCA1[gene] AND single_gene[prop] AND '
    '"criteria provided, conflicting classifications"[revstat]'
)

OUTPUT_FILE = (
    Path(__file__).resolve().parents[1]
    / "data" / "processed"
    / "brca1_conflict_candidates_pilot.csv"
)


def get_json(endpoint, params):

    response = requests.get(
        f"{BASE_URL}/{endpoint}",
        params=params,
        timeout=30
    )

    response.raise_for_status()
    return response.json()


def main():

    search_data = get_json(
        "esearch.fcgi",
        {
            "db": "clinvar",
            "term": QUERY,
            "retmode": "json",
            "retmax": 20,
            "tool": "brca_clinvar_audit"
        }
    )

    result = search_data["esearchresult"]
    record_ids = result["idlist"]

    print("Total matching records:", result["count"])
    print("Records selected for inspection:", len(record_ids))

    if not record_ids:
        print("No matching records found.")
        return

    time.sleep(0.4)

    summary_data = get_json(
        "esummary.fcgi",
        {
            "db": "clinvar",
            "id": ",".join(record_ids),
            "retmode": "json",
            "tool": "brca_clinvar_audit"
        }
    )

    summaries = summary_data["result"]

    rows = []

    for record_id in record_ids:

        record = summaries.get(record_id)

        if not record:
            continue

        germline = record.get("germline_classification") or {}
        supporting = record.get("supporting_submissions") or {}

        rcv_ids = supporting.get("rcv", [])
        scv_ids = supporting.get("scv", [])

        rows.append({
            "uid": record_id,
            "vcv_accession": record.get("accession_version", ""),
            "variant": record.get("title", ""),
            "classification": germline.get("description", ""),
            "review_status": germline.get("review_status", ""),
            "scv_count": len(scv_ids),
            "rcv_count": len(rcv_ids),
            "rcv_accessions": ";".join(rcv_ids)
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

        columns = list(rows[0].keys()) if rows else []

        writer = csv.DictWriter(
            file,
            fieldnames=columns
        )

        if columns:
            writer.writeheader()
            writer.writerows(rows)

    print("\nCandidate inspection complete.")
    print("Records saved:", len(rows))
    print("Output:", OUTPUT_FILE)


if __name__ == "__main__":
    main()