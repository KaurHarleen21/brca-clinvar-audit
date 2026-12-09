import csv
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

SUBMISSION_FILE = DATA_DIR / "brca_scv_submissions.csv"

AUDIT_FILE = DATA_DIR / "brca_rcv_disagreement_audit.csv"

PROFILE_FILE = DATA_DIR / "brca_rcv_review_profiles.csv"

SUMMARY_FILE = DATA_DIR / "brca_review_status_summary.csv"


def read_csv(path):

    with path.open(
        "r",
        encoding="utf-8",
        newline=""
    ) as file:

        return list(csv.DictReader(file))


def write_csv(path, rows):

    if not rows:
        print("No records to save:", path)
        return

    with path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0].keys())
        )

        writer.writeheader()
        writer.writerows(rows)


def normalize_status(status):

    return " ".join(
        (status or "").split()
    ).casefold()


def main():

    print("Loading submission and audit datasets...")

    submissions = read_csv(SUBMISSION_FILE)

    audit = read_csv(AUDIT_FILE)

    submissions_by_rcv = defaultdict(list)

    for row in submissions:

        submissions_by_rcv[
            row["rcv_accession"]
        ].append(row)

    profile_rows = []

    grouped_statuses = defaultdict(
        lambda: {
            "rcvs": set(),
            "scv_count": 0
        }
    )

    outcome_totals = Counter()

    for record in audit:

        rcv = record["rcv_accession"]

        genes = [
            gene.strip()
            for gene in record["gene"].split(";")
            if gene.strip()
        ]

        outcome = record[
            "submission_disagreement_status"
        ]

        rcv_submissions = submissions_by_rcv.get(
            rcv, []
        )

        for gene in genes:

            outcome_totals[
                (gene, outcome)
            ] += 1

            status_counts = Counter(
                normalize_status(row["review_status"])
                for row in rcv_submissions
            )

            profile_rows.append({

                "gene": gene,

                "rcv_accession": rcv,

                "vcv": record["vcv"],

                "disagreement_status": outcome,

                "germline_scv_count": len(
                    rcv_submissions
                ),

                "review_status_profile": "; ".join(
                    f"{status}: {count}"
                    for status, count in sorted(
                        status_counts.items()
                    )
                )

            })

            for status, count in status_counts.items():

                key = (gene, outcome, status)

                grouped_statuses[key]["rcvs"].add(
                    rcv
                )

                grouped_statuses[key]["scv_count"] += count

    summary_rows = []

    for key, values in sorted(
        grouped_statuses.items()
    ):

        gene, outcome, status = key

        total_rcvs = outcome_totals[
            (gene, outcome)
        ]

        rcvs_with_submissions = sum(
            1
            for row in profile_rows
            if row["gene"] == gene
            and row["disagreement_status"] == outcome
            and row["germline_scv_count"] > 0
        )

        summary_rows.append({

            "gene": gene,

            "disagreement_status": outcome,

            "individual_review_status": status,

            "rcvs_in_outcome": total_rcvs,

            "rcvs_with_germline_submissions": (
                rcvs_with_submissions
            ),

            "rcvs_containing_this_status": len(
                values["rcvs"]
            ),

            "scv_submission_count": (
                values["scv_count"]
            )

        })

    write_csv(
        PROFILE_FILE,
        profile_rows
    )

    write_csv(
        SUMMARY_FILE,
        summary_rows
    )

    print("\n========== REVIEW STATUS ANALYSIS ==========")

    print("Total RCV records:", len(audit))

    print("Total SCV submissions:", len(submissions))

    for gene in ["BRCA1", "BRCA2"]:

        print(f"\n========== {gene} ==========")

        for outcome in [
            "discordant",
            "concordant",
            "concordant_among_classified_submissions",
            "not_assessable"
        ]:

            total = outcome_totals[
                (gene, outcome)
            ]

            records = [
                row for row in profile_rows
                if row["gene"] == gene
                and row["disagreement_status"] == outcome
            ]

            with_submissions = sum(
                row["germline_scv_count"] > 0
                for row in records
            )

            print(f"\nOutcome: {outcome}")

            print("RCV records:", total)

            print(
                "RCVs with germline submissions:",
                with_submissions
            )

            print(
                "RCVs without germline submissions:",
                total - with_submissions
            )

            statuses = Counter()

            for row in records:

                for item in row["review_status_profile"].split("; "):

                    if ": " not in item:
                        continue

                    status, count = item.rsplit(": ", 1)

                    statuses[status] += int(count)

            print("Individual SCV review statuses:")

            for status, count in statuses.most_common():

                print(f"  {status}: {count}")

    print("\nREVIEW STATUS ANALYSIS COMPLETE")

    print("Saved:", PROFILE_FILE)

    print("Saved:", SUMMARY_FILE)


if __name__ == "__main__":
    main()