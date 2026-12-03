from datetime import datetime, timezone
from pathlib import Path
import json
import time
import requests


BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

GENES = ["BRCA1", "BRCA2"]
RECORDS_PER_GENE = 5

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "data" / "raw"

session = requests.Session()
session.headers.update({
    "User-Agent": "brca-clinvar-audit/0.1"
})


def get_json(endpoint, params):
    time.sleep(0.4)

    response = session.get(
        f"{BASE_URL}/{endpoint}",
        params=params,
        timeout=30
    )

    response.raise_for_status()
    return response.json()


def fetch_gene_records(gene):

    query = f"{gene}[gene] AND single_gene[prop]"

    search_data = get_json(
        "esearch.fcgi",
        {
            "db": "clinvar",
            "term": query,
            "retmode": "json",
            "retmax": RECORDS_PER_GENE,
            "tool": "brca_clinvar_audit"
        }
    )

    search_result = search_data["esearchresult"]
    record_ids = search_result.get("idlist", [])

    if not record_ids:
        print(f"No records found for {gene}")
        return

    summary_data = get_json(
        "esummary.fcgi",
        {
            "db": "clinvar",
            "id": ",".join(record_ids),
            "retmode": "json",
            "tool": "brca_clinvar_audit"
        }
    )

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    output = {
        "metadata": {
            "source": "NCBI ClinVar",
            "gene": gene,
            "query": query,
            "retrieved_at_utc": datetime.now(
                timezone.utc
            ).isoformat(),
            "total_matching_records": int(
                search_result["count"]
            )
        },
        "search_results": search_result,
        "variant_summaries": summary_data["result"]
    }

    output_file = OUTPUT_DIR / f"{gene.lower()}_pilot.json"

    with output_file.open("w", encoding="utf-8") as file:
        json.dump(output, file, indent=4)

    print(f"\nGene: {gene}")
    print(f"Matching records: {search_result['count']}")
    print(f"Records retrieved: {len(record_ids)}")
    print(f"Saved to: {output_file}")


def main():

    for gene in GENES:
        try:
            fetch_gene_records(gene)

        except requests.RequestException as error:
            print(f"Network error for {gene}: {error}")
            break

        except (KeyError, ValueError) as error:
            print(f"Data processing error for {gene}: {error}")
            break


if __name__ == "__main__":
    main()