import csv
from collections import defaultdict, Counter
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

SUBMISSION_FILE = DATA_DIR / "brca_scv_submissions.csv"

AUDIT_FILE = DATA_DIR / "brca_rcv_disagreement_audit.csv"

OUTPUT_FILE = DATA_DIR / "brca_rcv_review_association.csv"


CRITERIA_STATUSES = {
    "criteria provided, single submitter",
    "reviewed by expert panel",
    "practice guideline"
}


def read_csv(path):

    with path.open(
        "r",
        encoding="utf-8",
        newline=""
    ) as file:

        return list(csv.DictReader(file))


def normalize(value):

    return " ".join(
        (value or "").split()
    ).casefold()


def classification_group(value):

    value = normalize(value)

    pathogenic = {
        "pathogenic",
        "likely pathogenic",
        "pathogenic, low penetrance",
        "likely pathogenic, low penetrance",
        "established risk allele",
        "likely risk allele"
    }

    uncertain = {
        "uncertain significance",
        "uncertain risk allele",
        "vus-high",
        "vus-mid",
        "vus-low"
    }

    benign = {
        "benign",
        "likely benign"
    }

    if value in pathogenic:
        return "pathogenic_risk"

    if value in uncertain:
        return "uncertain"

    if value in benign:
        return "benign"

    return None


def save_csv(path, rows):

    if not rows:
        raise ValueError("No records generated.")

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


def main():

    print("Loading datasets...")

    submissions = read_csv(SUBMISSION_FILE)

    audit = read_csv(AUDIT_FILE)

    submissions_by_rcv = defaultdict(list)

    for row in submissions:

        gene = row["gene"]

        rcv = row["rcv_accession"]

        group = classification_group(
            row["classification"]
        )

        if group is None:
            continue

        submissions_by_rcv[
            (gene, rcv)
        ].append(row)

    output_rows = []

    for record in audit:

        gene = record["gene"]

        rcv = record["rcv_accession"]

        rcv_submissions = submissions_by_rcv.get(
            (gene, rcv), []
        )

        status_counts = Counter(
            normalize(row["review_status"])
            for row in rcv_submissions
        )

        criteria_count = sum(
            status_counts[status]
            for status in CRITERIA_STATUSES
        )

        no_criteria_count = status_counts.get(
            "no assertion criteria provided", 0
        )

        other_count = (
            len(rcv_submissions)
            - criteria_count
            - no_criteria_count
        )

        if not rcv_submissions:

            exposure = "no_classified_submissions"

        elif other_count > 0:

            exposure = "other_review_status_present"

        elif criteria_count > 0 and no_criteria_count > 0:

            exposure = "mixed_review_statuses"

        elif criteria_count > 0:

            exposure = "criteria_reviewed_only"

        else:

            exposure = "no_assertion_criteria_only"

        criteria_fraction = (
            criteria_count / len(rcv_submissions)
            if rcv_submissions else ""
        )

        output_rows.append({

            "gene": gene,

            "vcv": record["vcv"],

            "rcv_accession": rcv,

            "disagreement_status": record[
                "submission_disagreement_status"
            ],

            "classified_scv_count": len(
                rcv_submissions
            ),

            "criteria_reviewed_scv_count": criteria_count,

            "no_assertion_criteria_scv_count": (
                no_criteria_count
            ),

            "other_review_status_scv_count": other_count,

            "criteria_reviewed_fraction": criteria_fraction,

            "review_status_category": exposure,

            "aggregate_review_status": record[
                "aggregate_review_status"
            ]

        })

    save_csv(
        OUTPUT_FILE,
        output_rows
    )

    print("\n========== REVIEW ASSOCIATION DATASET ==========")

    for gene in ["BRCA1", "BRCA2"]:

        gene_records = [
            row for row in output_rows
            if row["gene"] == gene
        ]

        print(f"\n{gene}")

        print("Total RCVs:", len(gene_records))

        print(
            "Review-status composition:",
            dict(
                Counter(
                    row["review_status_category"]
                    for row in gene_records
                )
            )
        )

    print("\nDATASET COMPLETE")

    print("Rows generated:", len(output_rows))

    print("Saved:", OUTPUT_FILE)


if __name__ == "__main__":
    main()