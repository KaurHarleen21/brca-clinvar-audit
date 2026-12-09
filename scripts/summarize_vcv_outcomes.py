import csv
from collections import defaultdict, Counter
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

LINK_FILE = DATA_DIR / "brca_vcv_rcv_links.csv"

AUDIT_FILE = DATA_DIR / "brca_rcv_disagreement_audit.csv"

OUTPUT_FILE = DATA_DIR / "brca_vcv_outcome_summary.csv"


ASSESSABLE_STATUSES = {
    "concordant",
    "concordant_among_classified_submissions",
    "discordant"
}


def read_csv(path):

    with path.open(
        "r",
        encoding="utf-8",
        newline=""
    ) as file:

        return list(csv.DictReader(file))


def main():

    print("Loading datasets...")

    links = read_csv(LINK_FILE)

    audit = read_csv(AUDIT_FILE)

    audit_by_rcv = {}

    for row in audit:

        rcv = row["rcv_accession"]

        if rcv in audit_by_rcv:

            raise ValueError(
                f"Duplicate RCV found: {rcv}"
            )

        audit_by_rcv[rcv] = row

    variants = defaultdict(
        lambda: {
            "variant_names": set(),
            "rcvs": set()
        }
    )

    seen_relationships = set()

    for row in links:

        gene = row["gene"]

        vcv = row["vcv"]

        rcv = row["rcv_accession"]

        relationship = (gene, vcv, rcv)

        if relationship in seen_relationships:

            raise ValueError(
                f"Duplicate relationship: {relationship}"
            )

        seen_relationships.add(relationship)

        if rcv not in audit_by_rcv:

            raise ValueError(
                f"RCV missing from audit: {rcv}"
            )

        key = (gene, vcv)

        variants[key]["variant_names"].add(
            row["variant"]
        )

        variants[key]["rcvs"].add(rcv)

    output_rows = []

    for (gene, vcv), information in sorted(
        variants.items()
    ):

        rcv_statuses = []

        for rcv in sorted(information["rcvs"]):

            status = audit_by_rcv[rcv][
                "submission_disagreement_status"
            ]

            rcv_statuses.append(status)

        status_counts = Counter(rcv_statuses)

        assessable_count = sum(
            status_counts[status]
            for status in ASSESSABLE_STATUSES
        )

        discordant_count = status_counts["discordant"]

        has_assessable = assessable_count > 0

        has_discordance = discordant_count > 0

        if not has_assessable:

            vcv_status = "not_assessable"

        elif has_discordance:

            vcv_status = (
                "discordant_in_at_least_one_condition"
            )

        else:

            vcv_status = (
                "no_discordance_observed_in_assessable_conditions"
            )

        output_rows.append({

            "gene": gene,

            "vcv": vcv,

            "variant": "; ".join(
                sorted(information["variant_names"])
            ),

            "total_rcv_count": len(
                information["rcvs"]
            ),

            "assessable_rcv_count": assessable_count,

            "concordant_rcv_count": (
                status_counts["concordant"]
            ),

            "partially_concordant_rcv_count": (
                status_counts[
                    "concordant_among_classified_submissions"
                ]
            ),

            "discordant_rcv_count": discordant_count,

            "not_assessable_rcv_count": (
                status_counts["not_assessable"]
            ),

            "has_assessable_rcv": has_assessable,

            "has_discordant_rcv": has_discordance,

            "mixed_rcv_outcomes": (
                len(status_counts) > 1
            ),

            "vcv_outcome": vcv_status

        })

    if not output_rows:

        raise ValueError("No VCV records were generated.")

    columns = list(output_rows[0].keys())

    with OUTPUT_FILE.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=columns
        )

        writer.writeheader()

        writer.writerows(output_rows)

    print("\n========== VCV ANALYSIS COMPLETE ==========")

    for gene in ["BRCA1", "BRCA2"]:

        records = [
            row for row in output_rows
            if row["gene"] == gene
        ]

        total = len(records)

        assessable = sum(
            row["has_assessable_rcv"]
            for row in records
        )

        discordant = sum(
            row["has_discordant_rcv"]
            for row in records
        )

        unassessable = total - assessable

        mixed = sum(
            row["mixed_rcv_outcomes"]
            for row in records
        )

        print(f"\n{gene}")

        print("Sampled VCVs:", total)

        print(
            "VCVs with assessable RCVs:",
            assessable
        )

        print(
            "VCVs with discordant RCVs:",
            discordant
        )

        print(
            "VCVs with only unassessable RCVs:",
            unassessable
        )

        print(
            "VCVs with mixed RCV outcomes:",
            mixed
        )

        if assessable:

            print(
                "Discordance proportion:",
                f"{discordant / assessable * 100:.1f}%"
            )

    print("\nSaved:", OUTPUT_FILE)


if __name__ == "__main__":
    main()