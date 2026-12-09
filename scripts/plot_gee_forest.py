import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = ROOT / "data" / "processed" / "brca_review_status_gee_results.csv"
OUTPUT_DIR = ROOT / "figures"

PREDICTORS = {
    "C(gene)[T.BRCA2]": "BRCA2 vs BRCA1",
    "criteria_fraction_10pct":
        "Criteria-provided-or-higher\nreview-status fraction\n(per 10 percentage-point increase)",
    "log_scv_count":
        "ln(classified SCV submissions)\n(per one-unit increase)",
}


def load_results():
    with open(INPUT_FILE, newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))

    results = {}

    for row in rows:
        if row["model"] != "Model B":
            continue

        term = row["term"]

        if term not in PREDICTORS:
            continue

        if term in results:
            raise ValueError(f"Duplicate predictor: {term}")

        result = {
            "or": float(row["odds_ratio"]),
            "lower": float(row["ci_lower"]),
            "upper": float(row["ci_upper"]),
            "p": float(row["p_value"]),
            "observations": int(row["observations"]),
            "clusters": int(row["vcv_clusters"]),
        }

        if not (
            0 < result["lower"]
            <= result["or"]
            <= result["upper"]
        ):
            raise ValueError(f"Invalid confidence interval: {term}")

        results[term] = result

    if set(results) != set(PREDICTORS):
        raise ValueError("Missing Model B results.")

    return results


def create_figure(results):
    terms = list(PREDICTORS)

    fig, ax = plt.subplots(figsize=(10, 5.5))

    for position, term in enumerate(terms):

        result = results[term]

        ax.errorbar(
            result["or"],
            position,
            xerr=[[
                result["or"] - result["lower"]
            ], [
                result["upper"] - result["or"]
            ]],
            fmt="o",
            color="black",
            ecolor="tab:blue",
            capsize=4,
            markersize=6,
            linewidth=1.5
        )

        annotation = (
            f"{result['or']:.2f} "
            f"({result['lower']:.2f}–{result['upper']:.2f}); "
            f"p={result['p']:.3g}"
        )

        ax.text(
            1.04,
            position,
            annotation,
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=8.5
        )

    ax.axvline(
        1,
        color="gray",
        linestyle="--",
        linewidth=1
    )

    ax.set_xscale("log")

    ax.set_xlim(0.7, 4.3)

    ticks = [0.75, 1, 1.5, 2, 3, 4]

    ax.set_xticks(ticks)
    ax.set_xticklabels(["0.75", "1.0", "1.5", "2.0", "3.0", "4.0"])

    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels([PREDICTORS[term] for term in terms])

    ax.invert_yaxis()

    ax.set_xlabel("Adjusted odds ratio (log scale)")

    ax.set_title(
        "Opportunity-adjusted GEE model (Model B)",
        fontsize=13,
        pad=15
    )

    ax.grid(axis="x", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        1.04,
        1.025,
        "OR (95% CI); p-value",
        transform=ax.transAxes,
        fontsize=8.5
    )

    observations = results[terms[0]]["observations"]
    clusters = results[terms[0]]["clusters"]

    fig.text(
        0.5,
        0.025,
        f"{observations} RCV observations; "
        f"{clusters} VCV clusters. "
        "Dashed line indicates OR = 1.",
        ha="center",
        fontsize=8.5
    )

    fig.subplots_adjust(
        left=0.36,
        right=0.68,
        bottom=0.17,
        top=0.85
    )

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig.savefig(
        OUTPUT_DIR / "figure4_gee_forest.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT_DIR / "figure4_gee_forest.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

    print("Figure 4 saved successfully.")


def main():
    results = load_results()

    for term, result in results.items():
        print(
            PREDICTORS[term],
            "| OR:", round(result["or"], 3),
            "| CI:", round(result["lower"], 3),
            "to", round(result["upper"], 3),
            "| p:", result["p"]
        )

    create_figure(results)


if __name__ == "__main__":
    main()