import csv
import random
from pathlib import Path
from statistics import mean, median

from scipy import stats


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

INPUT_FILE = DATA_DIR / "brca_vcv_outcome_summary.csv"

SUMMARY_FILE = DATA_DIR / "brca_vcv_opportunity_summary.csv"

TEST_FILE = DATA_DIR / "brca_vcv_opportunity_comparison.csv"

BOOTSTRAP_ITERATIONS = 10000

RANDOM_SEED = 42

MULTIPLE_TESTING_FAMILY = (
    "Two exploratory Mann-Whitney U comparisons "
    "within the VCV opportunity analysis"
)


def read_csv(path):
    with path.open(
        "r",
        encoding="utf-8-sig",
        newline=""
    ) as file:

        return list(csv.DictReader(file))


def save_csv(path, rows):

    if not rows:
        raise ValueError(f"Cannot write an empty CSV: {path}")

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


def bootstrap_difference(values_1, values_2):

    if not values_1 or not values_2:
        raise ValueError("Bootstrap groups cannot be empty.")

    rng = random.Random(RANDOM_SEED)

    differences = []

    for _ in range(BOOTSTRAP_ITERATIONS):

        sample_1 = rng.choices(
            values_1,
            k=len(values_1)
        )

        sample_2 = rng.choices(
            values_2,
            k=len(values_2)
        )

        differences.append(
            mean(sample_2) - mean(sample_1)
        )

    differences.sort()

    lower = differences[
        int(0.025 * BOOTSTRAP_ITERATIONS)
    ]

    upper = differences[
        int(0.975 * BOOTSTRAP_ITERATIONS)
    ]

    return lower, upper


def apply_holm_correction(results):
    """
    Apply the Holm step-down correction to the two
    Mann-Whitney tests in this exploratory analysis.
    """

    if not results:
        raise ValueError("No statistical tests supplied.")

    indexed = sorted(
        range(len(results)),
        key=lambda index: results[index]["p_value"]
    )

    total_tests = len(results)

    running_maximum = 0.0

    for rank, index in enumerate(indexed):

        raw_p = float(results[index]["p_value"])

        adjusted = min(
            1.0,
            (total_tests - rank) * raw_p
        )

        running_maximum = max(
            running_maximum,
            adjusted
        )

        results[index]["holm_adjusted_p_value"] = running_maximum

        results[index]["multiple_testing_method"] = "Holm step-down"

        results[index]["multiple_testing_family"] = (
            MULTIPLE_TESTING_FAMILY
        )


def main():

    print("Loading VCV summary...")

    records = read_csv(INPUT_FILE)

    if not records:
        raise ValueError("VCV outcome summary is empty.")

    gene_data = {}

    summary_rows = []

    for gene in ["BRCA1", "BRCA2"]:

        gene_records = [
            row for row in records
            if row["gene"] == gene
        ]

        if not gene_records:
            raise ValueError(f"No VCV records found for {gene}")

        assessable_records = []

        for row in gene_records:

            assessable_count = int(
                row["assessable_rcv_count"]
            )

            discordant_count = int(
                row["discordant_rcv_count"]
            )

            if assessable_count < 0 or discordant_count < 0:
                raise ValueError(
                    f"Negative RCV counts for {row['vcv']}"
                )

            if discordant_count > assessable_count:
                raise ValueError(
                    f"Invalid RCV counts for {row['vcv']}"
                )

            if assessable_count > 0:

                assessable_records.append({

                    "vcv": row["vcv"],

                    "assessable_rcvs": assessable_count,

                    "discordant_rcvs": discordant_count,

                    "discordance_fraction": (
                        discordant_count / assessable_count
                    )

                })

        opportunities = [
            row["assessable_rcvs"]
            for row in assessable_records
        ]

        fractions = [
            row["discordance_fraction"]
            for row in assessable_records
        ]

        if not fractions:
            raise ValueError(
                f"No assessable VCVs for {gene}"
            )

        gene_data[gene] = {

            "sampled_vcvs": len(gene_records),

            "assessable_vcvs": len(fractions),

            "opportunities": opportunities,

            "fractions": fractions

        }

        discordant_variants = sum(
            value > 0 for value in fractions
        )

        summary_rows.append({

            "gene": gene,

            "sampled_vcvs": len(gene_records),

            "assessable_vcvs": len(assessable_records),

            "mean_assessable_rcvs_per_vcv": round(
                mean(opportunities), 4
            ),

            "median_assessable_rcvs_per_vcv": median(
                opportunities
            ),

            "total_assessable_rcvs": sum(opportunities),

            "total_discordant_rcvs": sum(
                row["discordant_rcvs"]
                for row in assessable_records
            ),

            "mean_vcv_discordance_fraction": round(
                mean(fractions), 4
            ),

            "median_vcv_discordance_fraction": round(
                median(fractions), 4
            ),

            "vcvs_with_discordance": discordant_variants,

            "vcv_discordance_proportion": round(
                discordant_variants / len(fractions), 4
            )

        })

    brca1 = gene_data["BRCA1"]
    brca2 = gene_data["BRCA2"]

    print("\n========== VCV-LEVEL ANALYSIS ==========")

    for gene, data in gene_data.items():

        print(f"\n{gene}")

        print("Sampled VCVs:", data["sampled_vcvs"])

        print(
            "Assessable VCVs:",
            data["assessable_vcvs"]
        )

        print(
            "Mean assessable RCVs per VCV:",
            round(mean(data["opportunities"]), 3)
        )

        print(
            "Mean within-VCV discordance fraction:",
            f"{mean(data['fractions']) * 100:.2f}%"
        )

        print(
            "Median within-VCV discordance fraction:",
            f"{median(data['fractions']) * 100:.2f}%"
        )

    opportunity_test = stats.mannwhitneyu(
        brca1["opportunities"],
        brca2["opportunities"],
        alternative="two-sided"
    )

    fraction_test = stats.mannwhitneyu(
        brca1["fractions"],
        brca2["fractions"],
        alternative="two-sided"
    )

    lower, upper = bootstrap_difference(
        brca1["fractions"],
        brca2["fractions"]
    )

    mean_difference = (
        mean(brca2["fractions"])
        - mean(brca1["fractions"])
    )

    summary_test_rows = [

        {
            "comparison": "Assessable RCVs per VCV",
            "test": "Mann-Whitney U",
            "p_value": opportunity_test.pvalue,
            "holm_adjusted_p_value": None,
            "multiple_testing_method": None,
            "multiple_testing_family": None,
            "bootstrap_ci_lower": "",
            "bootstrap_ci_upper": ""
        },

        {
            "comparison": "Within-VCV discordance fraction",
            "test": "Mann-Whitney U",
            "p_value": fraction_test.pvalue,
            "holm_adjusted_p_value": None,
            "multiple_testing_method": None,
            "multiple_testing_family": None,
            "bootstrap_ci_lower": lower,
            "bootstrap_ci_upper": upper
        }

    ]

    apply_holm_correction(summary_test_rows)

    print("\n========== GROUP COMPARISONS ==========")

    for row in summary_test_rows:

        print("\n", row["comparison"])

        print("Raw Mann-Whitney p-value:", row["p_value"])

        print(
            "Holm-adjusted p-value:",
            row["holm_adjusted_p_value"]
        )

    print(
        "\nMean discordance-fraction difference "
        "(BRCA2 - BRCA1):",
        f"{mean_difference * 100:.2f} percentage points"
    )

    print(
        "95% percentile bootstrap CI:",
        f"{lower * 100:.2f} to {upper * 100:.2f} percentage points"
    )

    print(
        "\nBootstrap iterations:",
        BOOTSTRAP_ITERATIONS
    )

    print("Bootstrap random seed:", RANDOM_SEED)

    print(
        "Multiple-testing family:",
        MULTIPLE_TESTING_FAMILY
    )

    save_csv(
        SUMMARY_FILE,
        summary_rows
    )

    save_csv(
        TEST_FILE,
        summary_test_rows
    )

    print("\nANALYSIS COMPLETE")

    print("Saved:", SUMMARY_FILE)

    print("Saved:", TEST_FILE)


if __name__ == "__main__":
    main()
