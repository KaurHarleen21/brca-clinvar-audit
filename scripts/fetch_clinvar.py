from datetime import datetime, timezone
from pathlib import Path
import json
import random
import time
import requests


BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

GENES = ["BRCA1", "BRCA2"]

SAMPLE_SIZE_PER_GENE = 400
RANDOM_SEED = 42
ESEARCH_BATCH_SIZE = 10000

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


def fetch_all_record_ids(gene, query):

    search_data = get_json(
        "esearch.fcgi",
        {
            "db": "clinvar",
            "term": query,
            "retmode": "json",
            "retmax": ESEARCH_BATCH_SIZE,
            "retstart": 0,
            "tool": "brca_clinvar_audit"
        }
    )

    search_result = search_data["esearchresult"]

    total_count = int(search_result["count"])

    record_ids = list(search_result.get("idlist", []))

    print(f"\n{gene}: {total_count} matching records")

    for retstart in range(
        ESEARCH_BATCH_SIZE,
        total_count,
        ESEARCH_BATCH_SIZE
    ):

        page_data = get_json(
            "esearch.fcgi",
            {
                "db": "clinvar",
                "term": query,
                "retmode": "json",
                "retmax": ESEARCH_BATCH_SIZE,
                "retstart": retstart,
                "tool": "brca_clinvar_audit"
            }
        )

        page_result = page_data["esearchresult"]

        if int(page_result["count"]) != total_count:
            raise ValueError(
                f"ClinVar record count changed during retrieval for {gene}"
            )

        page_ids = page_result.get("idlist", [])

        record_ids.extend(page_ids)

        print(
            f"Retrieved {len(record_ids)}/{total_count} record IDs"
        )

    if len(record_ids) != total_count:
        raise ValueError(
            f"Expected {total_count} IDs but retrieved "
            f"{len(record_ids)} for {gene}"
        )

    if len(set(record_ids)) != len(record_ids):
        raise ValueError(
            f"Duplicate record IDs detected for {gene}"
        )

    record_ids.sort(key=int)

    return total_count, record_ids


def fetch_gene_records(gene):

    query = f"{gene}[gene] AND single_gene[prop]"

    total_count, record_ids = fetch_all_record_ids(
        gene,
        query
    )

    if not record_ids:
        print(f"No records found for {gene}")
        return

    sample_size = min(
        SAMPLE_SIZE_PER_GENE,
        len(record_ids)
    )

    rng = random.Random(RANDOM_SEED)

    sampled_ids = rng.sample(
        record_ids,
        sample_size
    )

    print(f"Randomly selected: {len(sampled_ids)} VCVs")

    summary_data = get_json(
        "esummary.fcgi",
        {
            "db": "clinvar",
            "id": ",".join(sampled_ids),
            "retmode": "json",
            "tool": "brca_clinvar_audit"
        }
    )

    summaries = summary_data["result"]

    returned_uids = summaries.get("uids", [])

    missing_ids = set(sampled_ids) - set(returned_uids)

    if missing_ids:
        raise ValueError(
            f"Missing summaries for {len(missing_ids)} records"
        )

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    output = {

        "metadata": {

            "source": "NCBI ClinVar",

            "gene": gene,

            "query": query,

            "retrieved_at_utc": datetime.now(
                timezone.utc
            ).isoformat(),

            "total_matching_records": total_count,

            "sampling_frame_size": len(record_ids),

            "sampling_method": (
                "Simple random sampling without replacement"
            ),

            "random_seed": RANDOM_SEED,

            "sample_size_requested": SAMPLE_SIZE_PER_GENE,

            "sample_size_retrieved": len(sampled_ids),

            "sampling_frame_sorted_by": (
                "Numeric ClinVar UID"
            )
        },

        "search_results": {

            "count": str(total_count),

            "retmax": str(len(sampled_ids)),

            "retstart": "0",

            "idlist": sampled_ids
        },

        "variant_summaries": summaries

    }

    output_file = OUTPUT_DIR / f"{gene.lower()}_pilot.json"

    with output_file.open(
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(
            output,
            file,
            indent=4
        )

    variants_with_rcv = sum(
        bool(
            summaries.get(uid, {})
            .get("supporting_submissions", {})
            .get("rcv", [])
        )
        for uid in sampled_ids
    )

    print(f"\n{gene} COMPLETE")

    print("Total matching VCVs:", total_count)

    print("Randomly selected VCVs:", len(sampled_ids))

    print("VCVs with RCV links:", variants_with_rcv)

    print("Saved to:", output_file)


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