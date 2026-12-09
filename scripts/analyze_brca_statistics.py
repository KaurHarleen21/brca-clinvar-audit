import csv
import math
from pathlib import Path

from scipy import stats


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_DIR / "data" / "processed"

INPUT_FILE = DATA_DIR / "brca_vcv_outcome_summary.csv"

OUTPUT_FILE = DATA_DIR / "brca_statistical_comparison.csv"

CONFIDENCE_LEVEL = 0.95

Z_SCORE = stats.norm.ppf(0.975)


def read_csv(path):

    with path.open(
        "r",
        encoding="utf-8",
        newline=""
    ) as file:

        return list(csv.DictReader(file))


def save_csv(path, rows):

    if not rows:
        raise ValueError("No statistical results to save.")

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


def wilson_interval(successes, total):

    if total == 0:
        return None, None

    proportion = successes / total

    z_squared = Z_SCORE ** 2

    denominator = 1 + z_squared / total

    centre = (
        proportion + z_squared / (2 * total)
    ) / denominator

    margin = (
        Z_SCORE
        * math.sqrt(
            proportion * (1 - proportion) / total
            + z_squared / (4 * total ** 2)
        )
        / denominator
    )

    return centre - margin, centre + margin


def newcombe_difference_interval(
    successes_1,
    total_1,
    successes_2,
    total_2
):

    p1 = successes_1 / total_1
    p2 = successes_2 / total_2

    lower_1, upper_1 = wilson_interval(
        successes_1, total_1
    )

    lower_2, upper_2 = wilson_interval(
        successes_2, total_2
    )

    difference = p2 - p1

    lower = difference - math.sqrt(
        (p2 - lower_2) ** 2
        + (upper_1 - p1) ** 2
    )

    upper = difference + math.sqrt(
        (upper_2 - p2) ** 2
        + (p1 - lower_1) ** 2
    )

    return difference, lower, upper


def calculate_comparison(
    metric,
    numerator_1,
    denominator_1,
    numerator_2,
    denominator_2
):

    p1 = numerator_1 / denominator_1
    p2 = numerator_2 / denominator_2

    lower_1, upper_1 = wilson_interval(
        numerator_1, denominator_1
    )

    lower_2, upper_2 = wilson_interval(
        numerator_2, denominator_2
    )

    difference, difference_lower, difference_upper = (
        newcombe_difference_interval(
            numerator_1,
            denominator_1,
            numerator_2,
            denominator_2
        )
    )

    table = [
        [
            numerator_2,
            denominator_2 - numerator_2
        ],
        [
            numerator_1,
            denominator_1 - numerator_1
        ]
    ]

    fisher_result = stats.fisher_exact(
        table,
        alternative="two-sided"
    )

    return {

        "metric": metric,

        "brca1_events": numerator_1,

        "brca1_total": denominator_1,

        "brca1_proportion": round(p1, 4),

        "brca1_ci_lower": round(lower_1, 4),

        "brca1_ci_upper": round(upper_1, 4),

        "brca2_events": numerator_2,

        "brca2_total": denominator_2,

        "brca2_proportion": round(p2, 4),

        "brca2_ci_lower": round(lower_2, 4),

        "brca2_ci_upper": round(upper_2, 4),

        "difference_brca2_minus_brca1": round(
            difference, 4
        ),

        "difference_ci_lower": round(
            difference_lower, 4
        ),

        "difference_ci_upper": round(
            difference_upper, 4
        ),

        "odds_ratio_brca2_vs_brca1": round(
            fisher_result.statistic, 4
        ),

        "fisher_exact_p_value": fisher_result.pvalue,

        "holm_adjusted_p_value": None

    }


def apply_holm_correction(results):

    indexed = sorted(
        range(len(results)),
        key=lambda index: results[index][
            "fisher_exact_p_value"
        ]
    )

    running_maximum = 0

    total_tests = len(results)

    for rank, index in enumerate(indexed):

        raw_p = results[index]["fisher_exact_p_value"]

        adjusted = min(
            1.0,
            (total_tests - rank) * raw_p
        )

        running_maximum = max(
            running_maximum,
            adjusted
        )

        results[index]["holm_adjusted_p_value"] = round(
            running_maximum, 6
        )


def main():

    print("Loading VCV-level dataset...")

    records = read_csv(INPUT_FILE)

    gene_data = {}

    for gene in ["BRCA1", "BRCA2"]:

        gene_records = [
            row for row in records
            if row["gene"] == gene
        ]

        vcv_ids = [
            row["vcv"] for row in gene_records
        ]

        if len(vcv_ids) != len(set(vcv_ids)):
            raise ValueError(
                f"Duplicate VCVs detected for {gene}"
            )

        total = len(gene_records)

        if total != 400:
            raise ValueError(
                f"Expected 400 VCVs for {gene}, found {total}"
            )

        assessable = sum(
            row["has_assessable_rcv"].strip().casefold()
            == "true"
            for row in gene_records
        )

        discordant = sum(
            row["has_discordant_rcv"].strip().casefold()
            == "true"
            for row in gene_records
        )

        if discordant > assessable:
            raise ValueError(
                f"Discordant count exceeds assessable count for {gene}"
            )

        gene_data[gene] = {

            "total": total,

            "assessable": assessable,

            "discordant": discordant

        }

    brca1 = gene_data["BRCA1"]

    brca2 = gene_data["BRCA2"]

    print("\n========== DESCRIPTIVE RESULTS ==========")

    for gene, data in gene_data.items():

        assessable = data["assessable"]

        discordant = data["discordant"]

        print(f"\n{gene}")

        print("Sampled VCVs:", data["total"])

        print("Assessable VCVs:", assessable)

        print("VCVs with discordant RCVs:", discordant)

        print(
            "Assessability:",
            f"{assessable / data['total'] * 100:.2f}%"
        )

        print(
            "Discordance among assessable VCVs:",
            f"{discordant / assessable * 100:.2f}%"
        )

    print("\n========== STATISTICAL COMPARISONS ==========")

    results = [

        calculate_comparison(
            "VCV assessability",
            brca1["assessable"],
            brca1["total"],
            brca2["assessable"],
            brca2["total"]
        ),

        calculate_comparison(
            "Discordance among assessable VCVs",
            brca1["discordant"],
            brca1["assessable"],
            brca2["discordant"],
            brca2["assessable"]
        )

    ]

    apply_holm_correction(results)

    for result in results:

        print("\n", result["metric"])

        print(
            "BRCA1:",
            f'{result["brca1_proportion"] * 100:.2f}%'
        )

        print(
            "BRCA2:",
            f'{result["brca2_proportion"] * 100:.2f}%'
        )

        print(
            "Difference (percentage points):",
            f'{result["difference_brca2_minus_brca1"] * 100:.2f}'
        )

        print(
            "95% difference CI:",
            f'{result["difference_ci_lower"] * 100:.2f} to '
            f'{result["difference_ci_upper"] * 100:.2f}'
        )

        print(
            "Odds ratio (BRCA2 vs BRCA1):",
            result["odds_ratio_brca2_vs_brca1"]
        )

        print(
            "Fisher exact p-value:",
            result["fisher_exact_p_value"]
        )

        print(
            "Holm-adjusted p-value:",
            result["holm_adjusted_p_value"]
        )

    save_csv(
        OUTPUT_FILE,
        results
    )

    print("\nSTATISTICAL ANALYSIS COMPLETE")

    print("Saved:", OUTPUT_FILE)


if __name__ == "__main__":
    main()