import csv
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

SUBMISSION_FILE = DATA_DIR / "brca_scv_submissions.csv"
RCV_FILE = DATA_DIR / "brca_rcv_collection_log.csv"

OUTPUT_FILE = DATA_DIR / "brca_rcv_disagreement_audit.csv"


def clean_text(value):
    return " ".join((value or "").split())


def normalize_classification(classification):

    value = clean_text(classification).casefold()

    pathogenic_group = {
        "pathogenic",
        "likely pathogenic",
        "pathogenic, low penetrance",
        "likely pathogenic, low penetrance",
        "established risk allele",
        "likely risk allele"
    }

    uncertain_group = {
        "uncertain significance",
        "uncertain risk allele",
        "vus-high",
        "vus-mid",
        "vus-low"
    }

    benign_group = {
        "benign",
        "likely benign"
    }

    if value in pathogenic_group:
        return "pathogenic_risk"

    if value in uncertain_group:
        return "uncertain"

    if value in benign_group:
        return "benign"

    return None


def read_csv(path):

    with path.open(
        "r",
        newline="",
        encoding="utf-8"
    ) as file:

        return list(csv.DictReader(file))


def get_review_status_counts(submissions):

    return Counter(
        clean_text(row["review_status"]).casefold()
        for row in submissions
    )


def audit_rcv(rcv_record, submissions):

    groups = []

    unclassified_count = 0
    unmapped_count = 0

    original_classifications = []

    for submission in submissions:

        classification = clean_text(
            submission["classification"]
        )

        original_classifications.append(classification)

        normalized = classification.casefold()

        if normalized in {
            "",
            "not provided",
            "no classification provided"
        }:

            unclassified_count += 1
            continue

        group = normalize_classification(classification)

        if group is None:

            unmapped_count += 1
            continue

        groups.append(group)

    distinct_groups = set(groups)

    if len(groups) < 2:

        status = "not_assessable"

    elif len(distinct_groups) > 1:

        status = "discordant"

    elif unmapped_count == 0 and unclassified_count == 0:

        status = "concordant"

    else:

        status = "concordant_among_classified_submissions"

    review_counts = get_review_status_counts(
        submissions
    )

    criteria_provided = sum(
        count
        for status_name, count in review_counts.items()
        if status_name in {
            "criteria provided, single submitter",
            "reviewed by expert panel",
            "practice guideline"
        }
    )

    no_assertion_criteria = review_counts.get(
        "no assertion criteria provided", 0
    )

    return {

        "gene": rcv_record["gene"],

        "vcv": rcv_record["vcv"],

        "variant": rcv_record["variant"],

        "rcv_accession": rcv_record["rcv_accession"],

        "rcv_accession_version": rcv_record[
            "rcv_accession_version"
        ],

        "aggregate_classification": rcv_record[
            "aggregate_classification"
        ],

        "aggregate_review_status": rcv_record[
            "aggregate_review_status"
        ],

        "retrieval_status": rcv_record[
            "retrieval_status"
        ],

        "scv_submission_count": len(submissions),

        "classified_scv_count": len(groups),

        "unclassified_scv_count": unclassified_count,

        "unmapped_classification_count": unmapped_count,

        "pathogenic_risk_count": groups.count(
            "pathogenic_risk"
        ),

        "uncertain_count": groups.count(
            "uncertain"
        ),

        "benign_count": groups.count(
            "benign"
        ),

        "distinct_classification_groups": len(
            distinct_groups
        ),

        "classification_groups": ";".join(
            sorted(distinct_groups)
        ),

        "original_classifications": ";".join(
            sorted(set(original_classifications))
        ),

        "criteria_provided_scv_count": criteria_provided,

        "no_assertion_criteria_scv_count": (
            no_assertion_criteria
        ),

        "review_status_profile": "; ".join(
            f"{key}: {value}"
            for key, value in sorted(review_counts.items())
        ),

        "submission_disagreement_status": status

    }


def main():

    print("Loading ClinVar datasets...")

    rcv_records = read_csv(RCV_FILE)

    submissions = read_csv(SUBMISSION_FILE)

    submissions_by_rcv = defaultdict(list)

    for submission in submissions:

        rcv = submission["rcv_accession"]

        submissions_by_rcv[rcv].append(submission)

    print("RCV records loaded:", len(rcv_records))

    print("SCV submissions loaded:", len(submissions))

    audited_records = []

    seen_rcvs = set()

    for rcv_record in rcv_records:

        rcv = rcv_record["rcv_accession"]

        if rcv in seen_rcvs:

            raise ValueError(
                f"Duplicate RCV found: {rcv}"
            )

        seen_rcvs.add(rcv)

        rcv_submissions = submissions_by_rcv.get(
            rcv, []
        )

        result = audit_rcv(
            rcv_record,
            rcv_submissions
        )

        audited_records.append(result)

    columns = list(audited_records[0].keys())

    with OUTPUT_FILE.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=columns
        )

        writer.writeheader()

        writer.writerows(audited_records)

    print("\n========== AUDIT COMPLETE ==========")

    print("Total RCV records:", len(audited_records))

    print("Total SCV submissions:", len(submissions))

    for gene in ["BRCA1", "BRCA2"]:

        gene_records = [
            row for row in audited_records
            if gene in row["gene"].split(";")
        ]

        print(f"\n{gene}")

        print(
            "RCV records:",
            len(gene_records)
        )

        statuses = Counter(
            row["submission_disagreement_status"]
            for row in gene_records
        )

        for status, count in sorted(statuses.items()):

            print(status, ":", count)

        print(
            "Classifiable submissions:",
            sum(
                int(row["classified_scv_count"])
                for row in gene_records
            )
        )

    print("\nOverall classification results:")

    print(
        Counter(
            row["submission_disagreement_status"]
            for row in audited_records
        )
    )

    print("\nSaved to:", OUTPUT_FILE)


if __name__ == "__main__":
    main()