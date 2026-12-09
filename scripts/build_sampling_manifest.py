import csv
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

GENES = ("BRCA1", "BRCA2")
EXPECTED_SAMPLE_SIZE = 400
EXPECTED_SEED = 42

OUTPUT_FILE = (
    ROOT / "data" / "processed" / "brca_sampling_manifest.csv"
)

FIELDS = [
    "gene",
    "sample_order",
    "clinvar_uid",
    "vcv_accession",
    "vcv_accession_version",
    "variant_title",
    "source",
    "query",
    "retrieved_at_utc",
    "sampling_frame_size",
    "sample_size_requested",
    "sample_size_retrieved",
    "random_seed",
    "sampling_method",
    "sampling_frame_sorted_by",
    "sampling_frame_archive_status",
]


def load_gene_sample(gene):
    path = ROOT / "data" / "raw" / f"{gene.lower()}_pilot.json"

    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(encoding="utf-8") as handle:
        data = json.load(handle)

    metadata = data.get("metadata", {})
    search = data.get("search_results", {})
    summary_data = data.get("variant_summaries", {})

    if metadata.get("gene") != gene:
        raise ValueError(
            f"Gene metadata mismatch in {path}"
        )

    expected_query = f"{gene}[gene] AND single_gene[prop]"

    if metadata.get("query") != expected_query:
        raise ValueError(
            f"Unexpected ClinVar query for {gene}: "
            f"{metadata.get('query')}"
        )

    if metadata.get("random_seed") != EXPECTED_SEED:
        raise ValueError(
            f"Unexpected sampling seed for {gene}"
        )

    selected_uids = [
        str(uid) for uid in search.get("idlist", [])
    ]

    summary_uids = [
        str(uid) for uid in summary_data.get("uids", [])
    ]

    summaries = {
        str(uid): record
        for uid, record in summary_data.items()
        if uid != "uids"
    }

    frame_size = int(metadata.get("sampling_frame_size", -1))
    requested = int(metadata.get("sample_size_requested", -1))
    retrieved = int(metadata.get("sample_size_retrieved", -1))

    if frame_size != int(metadata.get("total_matching_records", -2)):
        raise ValueError(
            f"Sampling-frame metadata mismatch for {gene}"
        )

    if requested != EXPECTED_SAMPLE_SIZE:
        raise ValueError(
            f"Unexpected requested sample size for {gene}: {requested}"
        )

    if retrieved != EXPECTED_SAMPLE_SIZE:
        raise ValueError(
            f"Unexpected retrieved sample size for {gene}: {retrieved}"
        )

    if len(selected_uids) != EXPECTED_SAMPLE_SIZE:
        raise ValueError(
            f"Expected 400 selected UIDs for {gene}; "
            f"found {len(selected_uids)}"
        )

    if len(set(selected_uids)) != len(selected_uids):
        raise ValueError(
            f"Duplicate selected UID for {gene}"
        )

    if len(summary_uids) != EXPECTED_SAMPLE_SIZE:
        raise ValueError(
            f"Expected 400 summary UIDs for {gene}; "
            f"found {len(summary_uids)}"
        )

    if len(set(summary_uids)) != len(summary_uids):
        raise ValueError(
            f"Duplicate summary UID for {gene}"
        )

    if set(selected_uids) != set(summary_uids):
        raise ValueError(
            f"Selected UID and summary UID sets differ for {gene}"
        )

    if set(selected_uids) != set(summaries):
        raise ValueError(
            f"Summary dictionary keys do not match selected UIDs for {gene}"
        )

    retrieved_at = metadata.get("retrieved_at_utc", "")

    if not retrieved_at:
        raise ValueError(
            f"Missing retrieval timestamp for {gene}"
        )

    rows = []

    for order, uid in enumerate(selected_uids, start=1):
        record = summaries[uid]

        if str(record.get("uid", "")) != uid:
            raise ValueError(
                f"UID mismatch inside summary record: {gene} {uid}"
            )

        accession = record.get("accession", "")
        accession_version = record.get("accession_version", "")
        title = record.get("title", "")

        if not accession.startswith("VCV"):
            raise ValueError(
                f"Invalid VCV accession for {gene} UID {uid}: "
                f"{accession!r}"
            )

        if not accession_version.startswith(accession + "."):
            raise ValueError(
                f"VCV accession/version mismatch for {gene} UID {uid}"
            )

        rows.append({
            "gene": gene,
            "sample_order": order,
            "clinvar_uid": uid,
            "vcv_accession": accession,
            "vcv_accession_version": accession_version,
            "variant_title": title,
            "source": metadata.get("source", ""),
            "query": metadata["query"],
            "retrieved_at_utc": retrieved_at,
            "sampling_frame_size": frame_size,
            "sample_size_requested": requested,
            "sample_size_retrieved": retrieved,
            "random_seed": EXPECTED_SEED,
            "sampling_method": metadata.get("sampling_method", ""),
            "sampling_frame_sorted_by": metadata.get(
                "sampling_frame_sorted_by", ""
            ),
            "sampling_frame_archive_status": (
                "selected_UIDs_retained;"
                "complete_ordered_frame_not_archived"
            ),
        })

    return rows


def main():
    if OUTPUT_FILE.exists():
        raise FileExistsError(
            f"Output already exists: {OUTPUT_FILE}. "
            "No existing file will be overwritten."
        )

    rows = []

    for gene in GENES:
        gene_rows = load_gene_sample(gene)
        rows.extend(gene_rows)

        print(f"{gene}: {len(gene_rows)} records verified")

    counts = Counter(row["gene"] for row in rows)

    if len(rows) != 800:
        raise ValueError(
            f"Expected 800 manifest rows; found {len(rows)}"
        )

    if counts != Counter({"BRCA1": 400, "BRCA2": 400}):
        raise ValueError(
            f"Unexpected gene counts: {dict(counts)}"
        )

    keys = [
        (row["gene"], row["clinvar_uid"])
        for row in rows
    ]

    if len(keys) != len(set(keys)):
        raise ValueError(
            "Duplicate gene-UID combinations found"
        )

    created = False

    try:
        with OUTPUT_FILE.open(
            "x",
            encoding="utf-8",
            newline=""
        ) as handle:
            created = True

            writer = csv.DictWriter(
                handle,
                fieldnames=FIELDS
            )

            writer.writeheader()
            writer.writerows(rows)

        with OUTPUT_FILE.open(
            encoding="utf-8-sig",
            newline=""
        ) as handle:
            reader = csv.DictReader(handle)
            written_rows = list(reader)

        if reader.fieldnames != FIELDS:
            raise ValueError(
                "Written manifest columns failed validation"
            )

        if len(written_rows) != 800:
            raise ValueError(
                "Written manifest row count failed validation"
            )

    except Exception:
        if created and OUTPUT_FILE.exists():
            OUTPUT_FILE.unlink()
        raise

    print("\nSAMPLING MANIFEST CREATED")
    print("Total rows:", len(written_rows))
    print("BRCA1:", counts["BRCA1"])
    print("BRCA2:", counts["BRCA2"])
    print("Unique gene-UID pairs:", len(set(keys)))
    print("Output:", OUTPUT_FILE)


if __name__ == "__main__":
    main()
